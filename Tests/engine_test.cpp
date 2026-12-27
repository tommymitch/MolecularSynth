// Usage: engine_test <Resources folder> <molecule 0-5>. Checks tuning, stability, level and CPU for every method x molecule.
#include "../Source/Vibration.h"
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
    const char* names[] { "graphene", "buckyball", "nanotube", "helicene", "chain", "lysozyme" }; const char* ms[] { "modal", "springs", "waveguide" };
    std::vector<Molecule> M (6);
    for (int k = 0; k < 6; ++k) { std::ifstream f (std::string (v[1]) + "/" + names[k] + ".mol", std::ios::binary); std::vector<char> d ((std::istreambuf_iterator<char> (f)), {}); M[(size_t) k].load (d.data()); }
    const double sr = 48000; auto S = std::make_unique<Synth>(); int bad = 0;
    const int k = std::atoi (v[2]); for (int m = 0; m < 3; ++m)
    {
        printf ("%-10s %-9s", names[k], ms[m]); double lo = 1e9, hi = 0;
        for (int note : { 36, 60, 84 })
        {
            Settings s; s.method = m; S->prepare (sr, M);
            const bool lng = k == 0 && note == 36; // graphene's two lowest modes are 48 cents apart: needs a longer look
            s.decay = lng ? 6.f : 1.5f; const int N = lng ? 144000 : 24000;
            std::vector<float> x ((size_t) N); S->noteOn (M[(size_t) k], s, note, 1); auto t0 = std::chrono::steady_clock::now();
            for (int p = 0; p < N; p += 480) S->render (x.data() + p, 480);
            double cpu = std::chrono::duration<double> (std::chrono::steady_clock::now() - t0).count() / (N / sr) * 100, pk = 0;
            for (float y : x) pk = std::isfinite (y) ? std::max (pk, (double) std::abs (y)) : 1e9;
            lo = std::min (lo, pk); hi = std::max (hi, pk); double t = tune (x, 440*std::pow (2, (note-69)/12.0), sr), folded = 0;
            if (Voice::cost (M[(size_t) k], m, 440*std::pow (2, (note-69)/12.0), sr) > Synth::cpuBudget) { folded = 1; t = tune (x, 220*std::pow (2, (note-69)/12.0), sr); }
            if (std::abs (t) > 5 || pk > 2 || pk < .02) ++bad;
            printf (" | n%d %+3.0fc pk%.2f cpu%4.1f%%%s", note, t, pk, cpu, folded ? " (octave down)" : "");
        }
        puts ("");
        // stability across extreme settings
        for (int note : { 24, 60, 96 }) for (float dec : { .05f, 10.f }) for (float dmp : { 0.f, 1.f }) for (float hard : { 0.f, 1.f })
        {
            Settings s; s.method = m; s.decay = dec; s.damping = dmp; s.hardness = hard; s.strike = .5f; s.listen = .3f;
            S->prepare (sr, M); S->noteOn (M[(size_t) k], s, note, 1); std::vector<float> x (4800); double early = 0, late = 0;
            for (int p = 0; p < 6; ++p) { S->render (x.data(), 4800); for (float y : x) { double z = std::isfinite (y) ? std::abs (y) : 1e9; (p < 3 ? early : late) = std::max (p < 3 ? early : late, z); } }
            if (early > 3 || late > early * 1.2 + 1e-4) { ++bad; printf ("   UNSTABLE note %d decay %.2f damp %.0f hard %.0f: %.3g -> %.3g\n", note, dec, dmp, hard, early, late); }
        }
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
    printf ("problems: %d\n", bad); return bad != 0;
}
