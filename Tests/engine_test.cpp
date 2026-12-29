// Usage: engine_test <Resources folder> <molecule 0-29> <0 shape only, 1 real atoms>. Checks tuning, stability, level and CPU for every method x molecule.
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
    const char* names[] { "graphene", "buckyball", "nanotube", "helicene", "chain", "lysozyme", "dendrimer", "diamond", "dna", "insulin", "collagen", "gfp", "olanzapine", "lsd", "serotonin", "hiv_protease", "covid_spike", "covid_envelope", "cyclodextrin", "carbon_ring", "salt", "ice", "hiv_capsid", "mobius", "nanotorus", "zeolite", "dodecahedrane", "chlorophyll", "trna", "amyloid" }; const char* ms[] { "modal", "springs", "waveguide" };
    std::vector<Molecule> M (30);
    for (int k = 0; k < 30; ++k) { std::ifstream f (std::string (v[1]) + "/" + names[k] + ".mol", std::ios::binary); std::vector<char> d ((std::istreambuf_iterator<char> (f)), {}); M[(size_t) k].load (d.data(), std::atoi (v[3]) != 0); }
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
    for (int m : { 1 }) for (int note : { 40, 60 }) for (int ex : { Hit, Bow, Blow }) for (float ch : { 0.f, 1.f })
    {
        const auto& a = M[(size_t) k]; std::array<std::vector<float>, 2> x; std::array<double, 2> f {}; for (size_t way = 0; way < 2; ++way) { Settings s; s.method = m; s.excitation = ex; s.character = ch; s.hardness = .6f; s.allowBank = false; x[way].resize (7200); S->prepare (sr);
            if (way == 0) f[0] = S->noteOn (a, s, note, 1); else { auto& v = S->voices[0]; f[1] = 440 * std::pow (2, (note - 69) / 12.0); v.start (a, s, f[1], 1, sr, true); } S->render (x[way].data(), 7200); }
        if (std::abs (f[0] - f[1]) > .01) continue; // the direct one had to drop an octave
        double ab = 0, aa = 0, bb = 0; for (size_t q = 0; q < 7200; ++q) { ab += x[0][q] * x[1][q]; aa += x[0][q] * x[0][q]; bb += x[1][q] * x[1][q]; } const double like = ab / std::sqrt (aa * bb), loud = 10 * std::log10 (bb / aa);
        const bool ok = like > (ex == Blow ? .93 /* the hiss differs a little at the very top */ : .97) && std::abs (loud) < 1; if (! ok) printf ("   STAND-IN %s note %d %s character %.0f: match %.3f, level %+.1f dB\n", ms[m], note, ex == Hit ? "strike" : ex == Bow ? "bow" : "blow", ch, like, loud); bad += ! ok;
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
    // Picture: quiet before the strike, starts at the struck atom, travels outwards from atom to atom, stays bounded, fades out
    for (int ex : { Hit, Bow })
    {
        const auto& m = M[(size_t) k]; Strike s; s.atom = m.atomAt (voicing (m).strike); s.seconds = 10; s.settings.decay = 1; s.settings.excitation = ex; Vibration vib; std::vector<float> u; vib.add (m, s);
        vib.update (m, 10, u); float zero = 0, top = 0; for (float x : u) zero = std::max (zero, std::abs (x));
        std::vector<int> hops ((size_t) m.n, -1), queue { s.atom }; hops[(size_t) s.atom] = 0; for (size_t q = 0; q < queue.size(); ++q) for (int e = m.first[(size_t) queue[q]]; e < m.first[(size_t) queue[q] + 1]; ++e) if (const int j = m.dst[(size_t) e]; hops[(size_t) j] < 0) { hops[(size_t) j] = hops[(size_t) queue[q]] + 1; queue.push_back (j); }
        std::vector<std::vector<float>> film; std::vector<float> most ((size_t) m.n, 0.f); for (int f = 0; f <= 180; ++f) { vib.update (m, 10 + f / 60., u); film.push_back (u); for (size_t j = 0; j < u.size(); ++j) { most[j] = std::max (most[j], std::abs (u[j])); top = std::max (top, std::isfinite (u[j]) ? std::abs (u[j]) : 1e9f); } }
        int where = 0; for (int j = 0; j < m.n; ++j) if (std::abs (film[1][(size_t) j]) > std::abs (film[1][(size_t) where])) where = j; // the first frame, as it is soon on its way
        const double struck = std::abs (film[1][(size_t) s.atom]) / std::abs (film[1][(size_t) where]); // on a long chain the bump is many atoms wide, so its very top may sit a few along
        std::vector<double> way ((size_t) m.n, 1e30); way[(size_t) s.atom] = 0; // how long a wave should take to each atom: quick along strong bonds, slow along weak ones and past heavy atoms
        for (bool more = true; more;) { more = false; for (size_t e = 0; e < (size_t) m.e; ++e) { const auto i = (size_t) m.src[e], j = (size_t) m.dst[e]; const double z = way[i] + std::sqrt ((m.mass[i] + m.mass[j]) / 2 / m.k[e]); if (z < way[j] - 1e-9) { way[j] = z; more = true; } } }
        double at = 0, far = 0, tt = 0, hh = 0, th = 0; std::vector<double> t; for (size_t j = 0; j < u.size(); ++j) { size_t f = 0; while (std::abs (film[f][j]) <= (ex == Bow ? .2f : .5f) * most[j]) ++f; /* bowed ripples build up over several swings */ t.push_back ((double) f / 60); at += t[j] / m.n; far += way[j] / (double) m.n; } // when the wave reaches each atom
        for (size_t j = 0; j < u.size(); ++j) { tt += (t[j] - at) * (t[j] - at); hh += (way[j] - far) * (way[j] - far); th += (t[j] - at) * (way[j] - far); } const double follows = th / std::sqrt (tt * hh + 1e-30);
        { // the wave must carry to the far end: how much the farthest atoms move, compared with the nearest
            const size_t some = std::max<size_t> (1, u.size() * 15 / 100); double nearBy = 0, farOff = 0; for (size_t q = 0; q < some; ++q) for (size_t f = 90; f <= 180; ++f) /* once they have had time to cross */ { nearBy += std::pow (film[f][(size_t) queue[q]], 2); farOff += std::pow (film[f][(size_t) queue[u.size() - 1 - q]], 2); }
            const double carried = std::sqrt (farOff / nearBy); if (ex == Bow) printf ("picture    bow carries %.0f%% to the far end\n", 100 * carried); if (ex == Bow && carried < .15) { ++bad; puts ("   PICTURE stays near the bow  BAD"); }
        }
        if (ex == Bow) { double lean = 0, size = 0; for (size_t j = 0; j < u.size(); ++j) { double sum = 0; for (size_t f = 120; f <= 180; ++f) { sum += film[f][j] / 61; size += std::abs (film[f][j]) / 61; } lean += std::abs (sum); } if (lean > .35 * size) { ++bad; printf ("   PICTURE LEANS to one side while bowed: %.2f  BAD\n", lean / size); } } // over whole swings, movement should average out
        if (ex == Bow) { s.ends = true; s.seconds = 14; vib.add (m, s); } const bool ended = ! vib.update (m, 24, u), ok = zero < 1e-6f && (struck > .7 || ex == Bow) /* bowed movement is evened out, so there only the timing tells */ && follows > (ex == Hit ? .55 : .3) /* ripples reach tangled molecules by many ways at once */ && top > .3f && top < 40 && ended;
        printf ("picture    %-6s struck atom starts at %.0f%% of the brightest, arrival follows distance %.2f, brightest %.2f, fades out: %s%s\n", ex == Hit ? "strike" : "bow", 100 * struck, follows, top, ended ? "yes" : "NO", ok ? "" : "  BAD"); bad += ! ok;
    }
    { // the picture follows the decay: a longer one rings on longer after a strike, carries bowed ripples further, and lingers longer once the bow is lifted
        const auto& m = M[(size_t) k]; std::array<std::array<double, 3>, 3> r {}; const float decays[] { .15f, 1.f, 6.f };
        std::vector<double> way ((size_t) m.n, 1e30); const int from = m.atomAt (voicing (m).strike); way[(size_t) from] = 0; for (bool more = true; more;) { more = false; for (size_t e = 0; e < (size_t) m.e; ++e) if (const double z = way[(size_t) m.src[e]] + 1; z < way[(size_t) m.dst[e]]) { way[(size_t) m.dst[e]] = z; more = true; } }
        const double half = *std::max_element (way.begin(), way.end()) / 2;
        for (size_t d = 0; d < 3; ++d)
        {
            auto size = [&] (Vibration& vib, double t0, bool farOnly) { double sum = 0, near = 1e-30; std::vector<float> u; for (int f = 0; f < 60; ++f) { vib.update (m, t0 + f / 60., u); for (size_t j = 0; j < u.size(); ++j) (farOnly && way[j] <= half ? near : sum) += u[j] * u[j] / 60 / m.n; } return farOnly ? std::sqrt (sum / near) : std::sqrt (sum); };
            Strike s; s.atom = from; s.settings.decay = decays[d]; Vibration hit; hit.add (m, s); r[0][d] = size (hit, 1.5, false); s.settings.excitation = Bow; Vibration bow; bow.add (m, s); r[1][d] = size (bow, 3, true); s.ends = true; s.seconds = 5; bow.add (m, s); r[2][d] = size (bow, 6, false);
        }
        const char* what[] { "strike after 1.5 s", "bow reach", "bow lifted 1 s" }; for (size_t q = 0; q < 3; ++q) { const bool ok = q == 1 ? r[q][2] > 1.15 * r[q][0] /* tangled molecules are reached by many ways, so less evenly */ : r[q][0] < r[q][1] && r[q][1] < r[q][2] && r[q][2] > 1.4 * r[q][0]; printf ("picture at decay 0.15 / 1 / 6 s: %-18s %.2f %.2f %.2f%s\n", what[q], r[q][0], r[q][1], r[q][2], ok ? "" : "  BAD"); bad += ! ok; }
    }
    { // drift: the path is as short as can be, each step is a bond, and on the flat graphene sheet it runs straight
        const auto& m = M[(size_t) k]; PathFinder p; float worst = 0; bool joined = true; for (int a = 0; a < m.n; a += 1 + m.n / 25) for (int b = 0; b < m.n; b += 1 + m.n / 23)
        {
            p.find (m, a, b); joined &= p.path.front() == a && p.path.back() == b && (int) p.path.size() == p.hops[(size_t) a] + 1; const float *A = &m.xyz[3 * (size_t) a], *B = &m.xyz[3 * (size_t) b]; const float dx = B[0] - A[0], dy = B[1] - A[1], len = std::hypot (dx, dy) + 1e-9f;
            for (size_t q = 0; q + 1 < p.path.size(); ++q) { const int i = p.path[q], j = p.path[q + 1]; joined &= std::count (m.dst.begin() + m.first[(size_t) i], m.dst.begin() + m.first[(size_t) i + 1], j) == 1; const float *x = &m.xyz[3 * (size_t) i], *y = &m.xyz[3 * (size_t) j]; worst = std::max (worst, std::abs ((x[0] - A[0]) * dy - (x[1] - A[1]) * dx) / len / std::hypot (x[0] - y[0], x[1] - y[1], x[2] - y[2])); }
        }
        if (k == 0) printf ("drift path strays at most %.1f bond lengths from straight\n", worst); const bool ok = joined && (k != 0 || worst < 2); if (! ok) puts ("   PATH BAD"); bad += ! ok;
    }
    // Excitations: level, tuning, held notes stay up and end after release. Then stereo. Then folding.
    const auto& base = M[(size_t) k]; auto top = [] (const std::vector<float>& x, size_t from, size_t to) { double p = 0; for (size_t q = from; q < to; ++q) p = std::isfinite (x[q]) ? std::max (p, (double) std::abs (x[q])) : 1e9; return p; };
    for (int m = 0; m < 3; ++m) for (int ex : { Noise, Bow, Blow }) for (float dec : { .3f, 4.f })
    {
        Settings s; s.method = m; s.excitation = ex; s.decay = dec; s.listenRight = .4f; S->prepare (sr); std::vector<float> l (48000), r (48000); const double f0 = S->noteOn (base, s, 60, 1);
        S->render (l.data(), r.data(), 36000); S->noteOff (60); S->render (l.data() + 36000, r.data() + 36000, 12000);
        const double early = top (l, 0, 12000), held = top (l, 24000, 36000), right = top (r, 0, 36000), end = top (l, 47000, 48000); bool ok = early > .02 && early < 2 && right > .02 && right < 2;
        if (lasts (ex)) { std::vector<float> part (l.begin() + 14400, l.begin() + 36000); if (ex == Blow) { part.resize (192000); S->prepare (sr); S->noteOn (base, s, 60, 1); S->render (part.data(), 192000); } /* breath wavers from moment to moment, so listen for longer */ const double t = tune (part, f0, sr); ok &= held > .03 && held < 1 && std::abs (t) <= 5 && (dec > 1 || end < held * .1); }
        printf ("%-9s %-5s decay %.1f: early %.2f held %.2f right %.2f after release %.3f%s\n", ms[m], ex == Noise ? "noise" : ex == Bow ? "bow" : "blow", dec, early, held, right, end, ok ? "" : "  BAD"); bad += ! ok;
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
        for (int m = 0; m < 3; ++m) for (int ex : { Hit, Noise, Bow, Blow }) for (int note : { 36, 60, 84 })
        {
            Settings s; s.method = m; s.excitation = ex; s.character = 1; s.strike = w.strike; s.listen = w.listen; s.listenRight = w.listenRight; s.hardness = w.hardness; s.decay = w.decay; s.damping = w.damping;
            S->prepare (sr); std::vector<float> l (36000), r (36000); const double f0 = S->noteOn (base, s, note, 1); S->render (l.data(), r.data(), 36000); const double a = top (l, 0, 36000), b = top (r, 0, 36000);
            bool ok = a > .05 && a < 2.5 && b > .05 && b < 2.5; if (ex == Hit && note == 60 && k != 0) { const double t = tune (std::vector<float> (l.begin(), l.begin() + 24000), f0, sr); ok &= std::abs (t) <= 6; if (std::abs (t) > 6) printf ("   voice tuning %+.0fc\n", t); }
            if (! ok) { ++bad; printf ("   VOICE level: %s excitation %d note %d: %.3f %.3f\n", ms[m], ex, note, a, b); }
        }
        Settings s; s.character = 1; s.octaves = -1; S->prepare (sr); const double lower = S->noteOn (base, s, 60, 1); bad += std::abs (lower - 130.8128) > .01;
    }
    // Strike width, harmonic pull and drift: level and tuning at every setting, alone and together
    for (int m = 0; m < 3; ++m) for (int ex : { Hit, Noise, Bow, Blow }) for (int what = 0; what < 9; ++what)
    {
        const float table[9][4] { { .3f, 0, 0, 0 }, { 1, 0, 0, 0 }, { 0, .5f, 0, 0 }, { 0, 1, 0, 0 }, { 0, 0, .3f, 0 }, { 0, 0, 1, 0 }, { .5f, .7f, .7f, 0 }, { 0, 0, 0, 1 }, { .5f, .5f, .5f, .7f } }; const auto w = voicing (base); Settings s; s.method = m; s.excitation = ex; s.character = 1; s.strike = w.strike; s.listen = w.listen; s.listenRight = w.listenRight; s.hardness = w.hardness; s.decay = 2; s.damping = w.damping; s.width = table[what][0]; s.pull = table[what][1]; s.drift = table[what][2]; s.temperature = table[what][3];
        S->prepare (sr); std::vector<float> l (48000), r (48000); const double f0 = S->noteOn (base, s, 60, 1); const auto t0 = std::chrono::steady_clock::now(); S->render (l.data(), r.data(), 48000); const double cpu = std::chrono::duration<double> (std::chrono::steady_clock::now() - t0).count() * 100, a = top (l, 0, 48000), b = top (r, 0, 48000), t = tune (l, f0, sr);
        const bool ok = a > .05 && a < 2.5 && b > .05 && b < 2.5 && ((what > 3 && what != 7) || k == 0 || ex == Noise || std::abs (t) <= 6); if (! ok || (what == 5 && ex == Hit)) printf ("%s width %.1f pull %.1f drift %.1f heat %.1f %s excitation %d: %.2f %.2f, %+.0fc, cpu %.1f%%\n", ok ? "controls  " : "   CONTROLS BAD", s.width, s.pull, s.drift, s.temperature, ms[m], ex, a, b, t, cpu); bad += ! ok;
    }
    { // width: direct springs and resonators agree on a broad strike. Drift: springs and resonators agree while the listeners move
        for (int what = 0; what < 2; ++what) { std::array<std::vector<float>, 2> x; for (int m = 0; m < 2; ++m) { Settings s; s.method = m; s.hardness = 0; s.damping = .3f; s.allowBank = false; (what ? s.drift : s.width) = .6f; s.listenRight = .4f; x[(size_t) m].resize (4800); S->prepare (sr); S->noteOn (base, s, 48, 1); S->render (x[(size_t) m].data(), 4800); }
          double ab = 0, aa = 0, bb = 0; for (size_t q = 0; q < 4800; ++q) { ab += x[0][q] * x[1][q]; aa += x[0][q] * x[0][q]; bb += x[1][q] * x[1][q]; } const double like = ab / std::sqrt (aa * bb); printf ("%s: springs agree with resonators %.3f\n", what ? "drift" : "width", like); bad += like < .95; }
        // full pull: everything lands on a whole multiple of the note
        Settings s; s.pull = 1; s.decay = 3; s.hardness = .8f; s.character = 1; S->prepare (sr); const double f0 = S->noteOn (base, s, 60, 1); std::vector<float> x (48000); S->render (x.data(), 48000); double near = 0, all = 0;
        for (double f = f0 * .3; f < f0 * 10.5; f += f0 / 40) { double re = 0, im = 0; const double w = 2 * pi * f / sr, cs = std::cos (w), sn = std::sin (w); double c = 1, d = 0; for (size_t q = 9600; q < 48000; ++q) { const double h = .5 - .5 * std::cos (2 * pi * (double) (q - 9600) / 38400); re += h * c * x[q]; im += h * d * x[q]; const double t = c * cs - d * sn; d = c * sn + d * cs; c = t; } const double p = re * re + im * im, r = f / f0; all += p; if (std::abs (r - std::round (r)) < .05 && r > .8) near += p; }
        printf ("full pull: energy on the harmonics %.1f%%\n", 100 * near / all); bad += near / all < .98;
    }
    { // temperature: zero leaves no trace; heat makes notes fade sooner and overtones stray, the same way every time
        std::array<std::vector<float>, 4> x; for (size_t q = 0; q < 4; ++q) { Settings s; s.character = 1; s.decay = 2; s.damping = .1f; s.temperature = q < 2 ? 0.f : 1.f; x[q].resize (96000); S->prepare (sr); S->noteOn (base, s, 60, 1); S->render (x[q].data(), 96000); }
        auto power = [] (const std::vector<float>& y, size_t a, size_t b) { double e = 0; for (size_t q = a; q < b; ++q) e += y[q] * y[q]; return e; }; const double cold = power (x[0], 72000, 96000) / power (x[0], 0, 12000), hot = power (x[2], 72000, 96000) / power (x[2], 0, 12000);
        const bool ok = x[0] == x[1] && x[2] == x[3] && hot < cold * .2; printf ("temperature: left after 1.5 s, cold %.4f, hot %.6f%s\n", cold, hot, ok ? "" : "  BAD"); bad += ! ok;
        Settings s; s.character = 1; s.decay = 8; s.damping = 0; s.temperature = 1; S->prepare (sr); const double f0 = S->noteOn (base, s, 60, 1); std::vector<float> y (192000); S->render (y.data(), 192000); double peak = 0; for (float z : y) peak = std::isfinite (z) ? std::max (peak, (double) std::abs (z)) : 1e9; const double t = tune (y, f0, sr); if (peak > 2.5 || (k != 0 && std::abs (t) > 8)) { ++bad; printf ("   TEMPERATURE pitch %+.0fc peak %.2f  BAD\n", t, peak); }
    }
    { // isotopes: the first half is real chemistry, so only a little changes unless there is hydrogen; the second half is plain to hear. Always playable and in tune
        auto shift = [&] (const Molecule& f) { double worst = 0; for (size_t q = 1; q < (size_t) std::min (12, base.m); ++q) worst = std::max (worst, std::abs (600 * std::log2 ((double) f.lam[q] / f.lam[0] / ((double) base.lam[q] / base.lam[0])))); return worst; };
        std::array<double, 2> cents {}; bool ok = true; double took = 0; for (size_t q = 0; q < 2; ++q)
        {
            const auto t0 = std::chrono::steady_clock::now(); const auto f = refold (base, 1, q ? 1.f : .5f); took = std::chrono::duration<double> (std::chrono::steady_clock::now() - t0).count(); cents[q] = shift (*f); int swapped = 0; for (float h : f->heavy) swapped += h > .5f; ok &= swapped > 0 && f->massTotal > base.massTotal;
            for (int m = 0; m < 3; ++m) { Settings s; s.method = m; s.decay = 2; S->prepare (sr); const double f0 = S->noteOn (*f, s, 60, 1); std::vector<float> x (48000); S->render (x.data(), 48000); const double p = top (x, 0, 48000), t = tune (x, f0, sr); if (p < .02 || p > 2 || (std::abs (t) > 6 && f->lam[1] / f->lam[0] > 1.06f)) { ok = false; printf ("   ISOTOPE %s peak %.2f %+.0fc\n", ms[m], p, t); } }
        }
        ok &= cents[1] > 20; printf ("isotope: overtones shift by up to %.0f cents half way, %.0f at full (%.2f s)%s\n", cents[0], cents[1], took, ok ? "" : "  BAD"); bad += ! ok;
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
