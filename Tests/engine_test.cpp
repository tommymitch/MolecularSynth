// Usage: engine_test <Resources folder> <molecule 0-22> <0 shape only, 1 real atoms>. Checks tuning, stability, level and CPU for every method x molecule.
#include "../Source/PdbLoader.h"
#include "../Source/Vibration.h"
#include "../Source/Voicing.h"
#include <chrono>
#include <cstdio>
#include <fstream>
#include <iterator>
#include <string>
using namespace mol;
static double tune (const std::vector<float>& x, double f0, double sr)
{   // strongest peak within +-40 cents, Hann-windowed
    double best = 0, bc = 0;
    for (double c = -40; c <= 40; c += 1) { double w = 2*pi*f0*std::pow (2, c/1200)/sr, re = 0, im = 0; size_t N = x.size();
        double cr = 1, ci = 0, sr_ = std::cos (w), si = std::sin (w);
        for (size_t k = 0; k < N; ++k) { double h = x[k]*(0.5-0.5*std::cos (2*pi*k/N)); re += h*cr; im += h*ci; double t = cr*sr_-ci*si; ci = cr*si+ci*sr_; cr = t; }
        double p = re*re+im*im; if (p > best) { best = p; bc = c; } }
    return bc;
}
int main (int, char** v)
{
    const char* names[] { "graphene", "buckyball", "nanotube", "helicene", "chain", "lysozyme", "dendrimer", "diamond", "dna", "insulin", "collagen", "gfp", "olanzapine", "lsd", "serotonin", "hiv_protease", "covid_spike", "covid_envelope", "cyclodextrin", "carbon_ring", "salt", "ice", "hiv_capsid" }; const char* ms[] { "modal", "springs", "waveguide" };
    std::vector<Molecule> M (23);
    for (int k = 0; k < 23; ++k) { std::ifstream f (std::string (v[1]) + "/" + names[k] + ".mol", std::ios::binary); std::vector<char> d ((std::istreambuf_iterator<char> (f)), {}); M[(size_t) k].load (d.data(), std::atoi (v[3]) != 0); }
    const double sr = 48000; auto S = std::make_unique<Synth>(); int bad = 0;
    const int k = std::atoi (v[2]); for (int m = 0; m < 3; ++m)
    {
        printf ("%-10s %-9s", names[k], ms[m]); double lo = 1e9, hi = 0;
        for (int note : { 36, 60, 84 })
        {
            Settings s; s.method = m; S->prepare (sr);
            const bool lng = k == 0 && note == 36; // graphene's two lowest modes are 48 cents apart: needs a longer look
            s.decay = lng ? 6.f : 1.5f; const int N = lng ? 144000 : 24000;
            std::vector<float> x ((size_t) N); const double wanted = 440*std::pow (2, (note-69)/12.0), played = S->noteOn (M[(size_t) k], s, note, 1); auto t0 = std::chrono::steady_clock::now();
            for (int p = 0; p < N; p += 480) S->render (x.data() + p, 480);
            double cpu = std::chrono::duration<double> (std::chrono::steady_clock::now() - t0).count() / (N / sr) * 100, pk = 0;
            for (float y : x) pk = std::isfinite (y) ? std::max (pk, (double) std::abs (y)) : 1e9;
            lo = std::min (lo, pk); hi = std::max (hi, pk); const double t = tune (x, played, sr); const int octaves = (int) std::lround (std::log2 (wanted / played));
            if (std::abs (t) > 5 || pk > 2 || pk < .02) ++bad;
            printf (" | n%d %+3.0fc pk%.2f cpu%4.1f%%%s", note, t, pk, cpu, octaves == 0 ? "" : octaves == 1 ? " (octave down)" : " (TOO FAR DOWN)"); bad += octaves > 1;
        }
        puts ("");
        // stability across extreme settings
        for (int note : { 24, 60, 96 }) for (float dec : { .05f, 10.f }) for (float dmp : { 0.f, 1.f }) for (float hard : { 0.f, 1.f })
        {
            Settings s; s.method = m; s.decay = dec; s.damping = dmp; s.hardness = hard; s.strike = .5f; s.listen = .3f;
            s.allowBank = false; S->prepare (sr); S->noteOn (M[(size_t) k], s, note, 1); std::vector<float> x (4800); double early = 0, late = 0;
            for (int p = 0; p < 6; ++p) { S->render (x.data(), 4800); for (float y : x) { double z = std::isfinite (y) ? std::abs (y) : 1e9; (p < 3 ? early : late) = std::max (p < 3 ? early : late, z); } }
            if (early > 3 || late > early * (m == 2 ? 2.5 : 1.2) + 1e-4) /* the waveguide's close pairs beat slowly, so it may swell */ { ++bad; printf ("   UNSTABLE note %d decay %.2f damp %.0f hard %.0f: %.3g -> %.3g\n", note, dec, dmp, hard, early, late); }
        }
    }
    // Mass-spring must agree with the resonators, and the waveguide must not: same soft low note over its first 100 ms
    {
        std::array<std::vector<float>, 3> x; for (int m = 0; m < 3; ++m) { Settings s; s.method = m; s.hardness = 0; s.damping = .3f; s.allowBank = false; x[(size_t) m].resize (4800); S->prepare (sr); S->noteOn (M[(size_t) k], s, 48, 1); S->render (x[(size_t) m].data(), 4800); }
        auto match = [&x] (size_t a, size_t b) { double ab = 0, aa = 0, bb = 0; for (size_t q = 0; q < 4800; ++q) { ab += x[a][q] * x[b][q]; aa += x[a][q] * x[a][q]; bb += x[b][q] * x[b][q]; } return ab / std::sqrt (aa * bb); };
        const double sp = match (0, 1), wg = match (0, 2); printf ("agreement with resonators: springs %.3f, waveguide %.3f\n", sp, wg); bad += sp < .95 || wg > .9;
    }
    // The stand-in bank must match a direct simulation: ordinary strikes, dull and bright, over the first 150 ms
    for (int m : { 1 }) for (int note : { 40, 60 }) for (int ex : { Hit, Bow }) for (float ch : { 0.f, 1.f })
    {
        const auto& a = M[(size_t) k]; std::array<std::vector<float>, 2> x; std::array<double, 2> f {}; for (size_t way = 0; way < 2; ++way) { Settings s; s.method = m; s.excitation = ex; s.character = ch; s.hardness = .6f; s.allowBank = false; x[way].resize (7200); S->prepare (sr);
            if (way == 0) f[0] = S->noteOn (a, s, note, 1); else { auto& v = S->voices[0]; f[1] = 440 * std::pow (2, (note - 69) / 12.0); v.start (a, s, f[1], 1, sr, true); } S->render (x[way].data(), 7200); }
        if (std::abs (f[0] - f[1]) > .01) continue; // the direct one had to drop an octave
        double ab = 0, aa = 0, bb = 0; for (size_t q = 0; q < 7200; ++q) { ab += x[0][q] * x[1][q]; aa += x[0][q] * x[0][q]; bb += x[1][q] * x[1][q]; } const double like = ab / std::sqrt (aa * bb), loud = 10 * std::log10 (bb / aa);
        const bool ok = like > (m == 1 ? .97 : .9) && std::abs (loud) < 1; if (! ok) printf ("   STAND-IN %s note %d %s character %.0f: match %.3f, level %+.1f dB\n", ms[m], note, ex == Hit ? "strike" : "bow", ch, like, loud); bad += ! ok;
    }
    { // the waveguide is harmonic: energy sits at whole multiples of the note, whatever the molecule
        Settings s; s.method = Waveguide; s.character = 1; s.decay = 3; s.hardness = .8f; S->prepare (sr); const double f0 = S->noteOn (M[(size_t) k], s, 60, 1); std::vector<float> x (48000); S->render (x.data(), 48000); double near = 0, all = 0;
        for (double f = f0 * .3; f < f0 * 10.5; f += f0 / 40) { double re = 0, im = 0; const double w = 2 * pi * f / sr, cs = std::cos (w), sn = std::sin (w); double c = 1, d = 0; for (size_t q = 9600; q < 48000; ++q) { const double h = .5 - .5 * std::cos (2 * pi * (double) (q - 9600) / 38400); re += h * c * x[q]; im += h * d * x[q]; const double t = c * cs - d * sn; d = c * sn + d * cs; c = t; } const double p = re * re + im * im, r = f / f0; all += p; if (std::abs (r - std::round (r)) < .13 && r > .8) near += p; }
        printf ("waveguide  energy near the harmonics %.0f%%\n", 100 * near / all); bad += near / all < .8;
    }
    // Chords: eight notes across the keyboard all sound together, in every method, at the right pitch and within the CPU allowance
    for (int m = 0; m < 3; ++m)
    {
        Settings s; s.method = m; s.decay = 8; s.damping = .05f; s.excitation = Bow; s.listenRight = .4f; S->prepare (sr); bool pitch = true; for (int n : { 31, 43, 50, 55, 62, 69, 79, 91 }) pitch &= std::abs (S->noteOn (M[(size_t) k], s, n, .3f) - 440 * std::pow (2, (n - 69) / 12.0)) < .01;
        std::vector<float> l (24000), r (24000); const auto t0 = std::chrono::steady_clock::now(); for (int p = 0; p < 24000; p += 480) S->render (l.data() + p, r.data() + p, 480); const double cpu = std::chrono::duration<double> (std::chrono::steady_clock::now() - t0).count() * 200;
        int on = 0; for (auto& v : S->voices) on += v.active(); printf ("chord %-9s %d of 8 notes sounding, cpu %.0f%%%s\n", ms[m], on, cpu, on == 8 && pitch ? "" : "  BAD"); bad += on != 8 || ! pitch;
    }
    // Picture: quiet before the strike, starts at the struck atom, stays bounded, fades out
    {
        const auto& m = M[(size_t) k]; Strike s; s.atom = m.atomAt (.12f); s.seconds = 10; s.settings.decay = 1; Vibration vib; std::vector<float> u; vib.add (m, s);
        vib.update (m, 10, u); float zero = 0, top = 0; for (float x : u) zero = std::max (zero, std::abs (x));
        vib.update (m, 10.03, u); int where = 0; for (int j = 0; j < m.n; ++j) if (std::abs (u[(size_t) j]) > std::abs (u[(size_t) where])) where = j;
        for (int f = 0; f < 60; ++f) { vib.update (m, 10 + f / 60., u); for (float x : u) top = std::max (top, std::isfinite (x) ? std::abs (x) : 1e9f); }
        const bool ended = ! vib.update (m, 13, u); const bool ok = zero < 1e-6f && std::abs (u[(size_t) where]) < 1 && top > .3f && top < 30 && ended;
        printf ("picture    struck atom %d, first moves most at %d, brightest %.2f, fades out: %s\n", s.atom, where, top, ended ? "yes" : "NO"); bad += ! ok;
    }
    // Excitations: level, tuning, held notes stay up and end after release. Then stereo. Then folding.
    const auto& base = M[(size_t) k]; auto top = [] (const std::vector<float>& x, size_t from, size_t to) { double p = 0; for (size_t q = from; q < to; ++q) p = std::isfinite (x[q]) ? std::max (p, (double) std::abs (x[q])) : 1e9; return p; };
    for (int m = 0; m < 3; ++m) for (int ex : { Noise, Bow }) for (float dec : { .3f, 4.f })
    {
        Settings s; s.method = m; s.excitation = ex; s.decay = dec; s.listenRight = .4f; S->prepare (sr); std::vector<float> l (48000), r (48000); const double f0 = S->noteOn (base, s, 60, 1);
        S->render (l.data(), r.data(), 36000); S->noteOff (60); S->render (l.data() + 36000, r.data() + 36000, 12000);
        const double early = top (l, 0, 12000), held = top (l, 24000, 36000), right = top (r, 0, 36000), end = top (l, 47000, 48000); bool ok = early > .02 && early < 2 && right > .02 && right < 2;
        if (ex == Bow) { std::vector<float> part (l.begin() + 14400, l.begin() + 36000); const double t = tune (part, f0, sr); ok &= held > .03 && held < 1 && std::abs (t) <= 5 && (dec > 1 || end < held * .1); }
        printf ("%-9s %-5s decay %.1f: early %.2f held %.2f right %.2f after release %.3f%s\n", ms[m], ex == Noise ? "noise" : "bow", dec, early, held, right, end, ok ? "" : "  BAD"); bad += ! ok;
    }
    { // the waveguide picks its vibrations to suit both sides, so there the check is that swapping the listening points swaps the channels
        Settings a; a.method = Waveguide; a.listen = .9f; a.listenRight = .3f; Settings b = a; std::swap (b.listen, b.listenRight); std::vector<float> l (9600), r (9600), x (9600), y (9600);
        S->prepare (sr); S->noteOn (base, a, 50, 1); S->render (l.data(), r.data(), 9600); S->prepare (sr); S->noteOn (base, b, 50, 1); S->render (x.data(), y.data(), 9600);
        double d = 0; for (size_t q = 0; q < 9600; ++q) d = std::max ({ d, (double) std::abs (l[q] - y[q]), (double) std::abs (r[q] - x[q]) }); if (d > 1e-4) { ++bad; printf ("STEREO wrong, waveguide swap: %g\n", d); }
    }
    for (int m = 0; m < 2; ++m) // the right channel is exactly what listening there alone would give
    {
        Settings a; a.method = m; a.listen = .9f; a.listenRight = .3f; Settings b = a; b.listen = .3f; b.listenRight = -1; std::vector<float> l (9600), r (9600), x (9600), y (9600);
        S->prepare (sr); S->noteOn (base, a, 50, 1); S->render (l.data(), r.data(), 9600); S->prepare (sr); S->noteOn (base, b, 50, 1); S->render (x.data(), y.data(), 9600);
        double d = 0, e = 0; for (size_t q = 0; q < 9600; ++q) { d = std::max (d, (double) std::abs (r[q] - x[q])); e = std::max (e, (double) std::abs (x[q] - y[q])); } if (d > 1e-4 || e > 0) { ++bad; printf ("STEREO wrong, method %d: %g %g\n", m, d, e); }
    }
    { // the molecule's own voice, with full character: level, tuning, both sides, every method and excitation
        const auto t0 = std::chrono::steady_clock::now(); const auto w = voicing (base); const double took = std::chrono::duration<double> (std::chrono::steady_clock::now() - t0).count();
        printf ("voice %-14s strike %.2f listen %.2f/%.2f hardness %.2f decay %.2f damping %.2f octaves %+d (%.0f ms)\n", names[k], w.strike, w.listen, w.listenRight, w.hardness, w.decay, w.damping, w.octaves, took * 1000); bad += took > .15;
        for (int m = 0; m < 3; ++m) for (int ex : { Hit, Noise, Bow }) for (int note : { 36, 60, 84 })
        {
            Settings s; s.method = m; s.excitation = ex; s.character = 1; s.strike = w.strike; s.listen = w.listen; s.listenRight = w.listenRight; s.hardness = w.hardness; s.decay = w.decay; s.damping = w.damping;
            S->prepare (sr); std::vector<float> l (36000), r (36000); const double f0 = S->noteOn (base, s, note, 1); S->render (l.data(), r.data(), 36000); const double a = top (l, 0, 36000), b = top (r, 0, 36000);
            bool ok = a > .05 && a < 2.5 && b > .05 && b < 2.5; if (ex == Hit && note == 60 && k != 0) { const double t = tune (std::vector<float> (l.begin(), l.begin() + 24000), f0, sr); ok &= std::abs (t) <= 6; if (std::abs (t) > 6) printf ("   voice tuning %+.0fc\n", t); }
            if (! ok) { ++bad; printf ("   VOICE level: %s excitation %d note %d: %.3f %.3f\n", ms[m], ex, note, a, b); }
        }
        Settings s; s.character = 1; s.octaves = -1; S->prepare (sr); const double lower = S->noteOn (base, s, 60, 1); bad += std::abs (lower - 130.8128) > .01;
    }
    if (base.folds())
    {
        for (float fold : { 1.f, .5f, .2f, 0.f })
        {
            const auto t0 = std::chrono::steady_clock::now(); const auto f = refold (base, fold); const double took = std::chrono::duration<double> (std::chrono::steady_clock::now() - t0).count(); bool ok = true;
            printf ("fold %.1f %.2fs overtones", fold, took); for (int q = 0; q < 6; ++q) printf (" %.2f", std::sqrt (f->lam[(size_t) q] / f->lam[0]));
            if (fold == 1) for (int q = 0; q < 40 && q < base.m; ++q) ok &= std::abs (f->lam[(size_t) q] / base.lam[(size_t) q] - 1) < .002f;
            for (int m = 0; m < 3; ++m) for (int note : { 36, 60 }) { Settings s; s.method = m; S->prepare (sr); std::vector<float> x (24000); const double f0 = S->noteOn (*f, s, note, 1); S->render (x.data(), 24000); const double p = top (x, 0, 24000); const int down = (int) std::lround (std::log2 (440 * std::pow (2, (note - 69) / 12.0) / f0)); if (down) printf (" [%s n%d %d down]", ms[m], note, down); if (p < .02 || p > 2) { ok = false; printf (" PEAK %s %.3f", ms[m], p); } }
            puts (ok ? "" : "  BAD"); bad += ! ok;
        }
    }
    else puts ("fold: no cross-links");
    printf ("problems: %d\n", bad); return bad != 0;
}
