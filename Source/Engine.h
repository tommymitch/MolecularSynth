// Molecular synth engine (no JUCE). One bond network, three ways of making it sound:
//   Modal      - the network's natural vibrations, solved in advance and played as resonators
//   MassSpring - atoms are masses, bonds are springs, stepped in time (finite differences)
//   Waveguide  - bonds are pairs of delay lines, atoms are scattering junctions
// All three share tuning, damping, strike and level, so switching compares only the method.
#pragma once
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>

namespace mol
{
constexpr double pi = 3.14159265358979323846;
enum Method { Modal, MassSpring, Waveguide };

struct Molecule
{
    int n = 0, e = 0, m = 0;                 // atoms, directed bonds, modes
    std::vector<int> src, dst, rev, first;   // directed bonds sorted by src; rev = the opposite direction
    std::vector<int> element;                // C H N O S P, then the rest of the list in PdbLoader.h
    std::vector<char> weak;                  // hydrogen bonds, drawn thinner
    std::vector<float> xyz, mass, k, lam, V; // k = bond strengths; V is [atom * m + mode]
    float lamMax = 0, massTotal = 0;
    // Waveguide: each junction's share of every bond, plus a stub (a delay line back to itself) that supplies the
    // rest of the atom's mass. With these weights its vibrations have exactly the same shapes as the masses and springs.
    // Every atom gets the same number of slots (unused ones have no weight), which keeps the inner loop fast.
    static constexpr int maxAtoms = 700, maxSlots = 6;
    int slots = 4;                           // six only if some atom needs them, which is rare
    uint64_t id = 0;                         // different for every molecule loaded
    std::vector<float> share, stub; std::vector<int> from; float c = 1;
    float theta (int mode) const { return 2 * std::asin (std::sqrt (std::min (1.f, lam[(size_t) mode] / (2 * c)))); }

    void load (const void* data, bool realAtoms)
    {
        auto* p = static_cast<const char*> (data);
        auto get = [&p] (auto& v, size_t count) { v.resize (count); std::memcpy (v.data(), p, count * 4); p += count * 4; };
        std::vector<int> h; get (h, 2); n = h[0]; e = h[1]; m = n - 1;
        get (src, (size_t) e); get (dst, (size_t) e); get (element, (size_t) n); get (xyz, (size_t) n * 3);
        auto* second = p + ((size_t) n + (size_t) e + (size_t) m + (size_t) n * (size_t) m) * 4; // data comes twice: shape only, then real atoms
        std::vector<float> realStrength ((size_t) e); std::memcpy (realStrength.data(), second + n * 4, (size_t) e * 4);
        weak.resize ((size_t) e); for (size_t q = 0; q < (size_t) e; ++q) weak[q] = realStrength[q] < 0.1f;
        if (realAtoms) p = second;
        get (mass, (size_t) n); get (k, (size_t) e); get (lam, (size_t) m); get (V, (size_t) n * m);
        connect();
    }
    // Works out everything that follows from the atoms, bonds and modes.
    void connect()
    {
        static std::atomic<uint64_t> counter { 0 }; id = ++counter;
        lamMax = lam.back(); massTotal = 0; for (float x : mass) massTotal += x;
        std::vector<float> pull ((size_t) n, 0.f); for (size_t q = 0; q < (size_t) e; ++q) pull[(size_t) src[q]] += k[q];
        c = 0; for (size_t j = 0; j < (size_t) n; ++j) c = std::max (c, pull[j] / mass[j]);
        first.assign ((size_t) n + 1, 0);
        for (int s : src) ++first[(size_t) s + 1];
        for (int i = 0; i < n; ++i) first[(size_t) i + 1] += first[(size_t) i];
        slots = 4; for (int i = 0; i < n; ++i) if (first[(size_t) i + 1] - first[(size_t) i] > 4) slots = maxSlots;
        rev.resize ((size_t) e);
        for (int a = 0; a < e; ++a)
            for (int b = first[(size_t) dst[(size_t) a]]; b < first[(size_t) dst[(size_t) a] + 1]; ++b)
                if (dst[(size_t) b] == src[(size_t) a]) rev[(size_t) a] = b;
        share.assign ((size_t) (n * slots), 0.f); from.resize ((size_t) (n * slots)); stub.resize ((size_t) n);
        for (size_t q = 0; q < from.size(); ++q) from[q] = (int) q;
        auto slotOf = [this] (int q) { return src[(size_t) q] * slots + q - first[(size_t) src[(size_t) q]]; };
        for (int q = 0; q < e; ++q)
        {
            const auto s = (size_t) slotOf (q); from[s] = slotOf (rev[(size_t) q]);
            share[s] = k[(size_t) q] / (c * mass[(size_t) src[(size_t) q]]);
        }
        for (size_t j = 0; j < (size_t) n; ++j) stub[j] = std::max (0.f, 1 - pull[j] / (c * mass[j]));
    }
    int atomAt (float pos) const { return std::clamp ((int) std::lround (pos * (float) (n - 1)), 0, n - 1); }
};

struct Settings
{
    int method = Modal;
    float strike = 0.12f, listen = 1.0f;  // position along the molecule, 0..1
    float decay = 1.5f;                   // seconds for the fundamental to fall 60 dB
    float damping = 0.1f;                 // 0..1, how much faster high overtones die
    float hardness = 0.5f;                // 0 soft mallet .. 1 hard hammer
};

// Shared by the sound and the picture.
inline double strikeSeconds (float hardness, double f0) { return std::min (0.004 * std::pow (0.03, (double) hardness), 0.8 / f0); } // never longer than the note's own cycle
inline double strikeSpectrum (double x) // raised-cosine pulse, x = frequency * length
{
    return std::abs (x) < 1e-6 ? 1.0 : std::abs (x - 1) < 1e-4 ? 0.5 : std::sin (pi * x) / (pi * x * (1 - x * x));
}
inline double fadeRate (const Settings& s, double r2) { return 6.91 / std::max (0.02f, s.decay) * (1 + s.damping * s.damping * (r2 - 1)); } // r2 = (mode / lowest mode)^2

class Voice
{
public:
    void allocate()
    {
        constexpr int maxAtoms = Molecule::maxAtoms;
        a.assign ((size_t) maxAtoms, 0); b = c = d = g = a;
        ring.assign ((size_t) ringSize * (size_t) (maxAtoms * (Molecule::maxSlots + 1)), 0);
        in.assign ((size_t) (maxAtoms * (Molecule::maxSlots + 1)), 0);
    }
    bool active() const { return mol != nullptr; }
    void stop() { mol = nullptr; last = 0; }

    void start (const Molecule& molecule, const Settings& s, double f0, float velocity, double sampleRate)
    {
        mol = &molecule; method = s.method; sr = sampleRate; age = 0; last = 0; quiet = 0;
        i = mol->atomAt (s.strike); o = mol->atomAt (s.listen);
        s0 = fadeRate (s, 1); hf = s.damping * s.damping;
        // Strike: a raised-cosine force pulse. Harder = shorter.
        pulseSeconds = strikeSeconds (s.hardness, f0);
        level = velocity * normalise (f0);
        if (method == Modal) startModal (f0); else if (method == MassSpring) startSprings (f0); else startWaveguide (f0);
    }

    void render (float* out, int num)
    {
        float peak = 0;
        for (int k = 0; k < num; ++k)
        {
            float y = method == Modal ? tickModal() : method == MassSpring ? tickSprings() : tickWaveguide();
            last = y * level; out[k] += last; peak = std::max (peak, std::abs (last)); ++age;
        }
        quiet = peak < 1.0e-5f ? quiet + num : 0;
        if ((quiet > sr * 0.1 && age > sr * 0.1) || ! std::isfinite (peak)) stop();
    }
    float last = 0;
    long age = 0;
    int stepsPerSample() const { return method == MassSpring ? os : method == Waveguide ? (int) std::ceil (ticks) : 1; }

    // Rough share of one CPU core this note will use (measured on Apple silicon).
    static double cost (const Molecule& m, int method, double f0, double sr)
    {
        if (method == Modal) return m.m * sr * 0.4e-9;
        if (method == MassSpring) return m.e * sr * springSteps (m, f0, sr) * 0.7e-9;
        const double th = m.theta (0); return m.n * std::max (2.0, std::ceil (th * sr / (2 * pi * f0))) * 2 * pi * f0 / th * 2.2e-9;
    }
    double share = 0;

private:
    static int springSteps (const Molecule& m, double f0, double sr)
    {
        const double ratio = m.lamMax / m.lam[0]; int n = 1;
        while (n < 64 && 4 * std::pow (std::sin (std::min (pi / 2, pi * f0 / (sr * n))), 2) * ratio >= 3.2) ++n;
        return n;
    }
    static constexpr int ringSize = 512; // power of two
    double pulse (double t) const { return t < pulseSeconds ? 0.5 - 0.5 * std::cos (2 * pi * t / pulseSeconds) : 0.0; }

    // Estimated loudness from the modes, so every molecule / method / note comes out at a similar level.
    float normalise (double f0) const
    {
        const bool wg = method == Waveguide; const int m = mol->m;
        const float* Vi = mol->V.data() + i * m; const float* Vo = mol->V.data() + o * m;
        const double w1 = 2 * pi * f0 / sr;
        double sum = 0, floor = 0;
        for (int k = 0; k < m; ++k)
        {
            const double r = wg ? mol->theta (k) / mol->theta (0) : std::sqrt (mol->lam[(size_t) k] / mol->lam[0]);
            const double w = w1 * r; if (w > 0.9 * pi) continue;
            const double x = f0 * r * pulseSeconds;  // spectrum of the raised-cosine pulse
            const double G = pulseSeconds * sr * 0.5 * strikeSpectrum (x);
            const double q = G / (wg ? w : std::sin (w)); sum += std::pow (Vi[k] * Vo[k] * q, 2.0); floor += std::pow (q / mol->massTotal, 2.0);
        }
        return (float) (0.2 / std::sqrt (std::max (sum, 0.05 * floor) + 1e-30)); // floor: don't boost near-silent positions
    }

    //== Modal ==
    void startModal (double f0)
    {
        count = 0; const int m = mol->m;
        for (int k = 0; k < m; ++k)
        {
            const double r2 = mol->lam[(size_t) k] / mol->lam[0], w = 2 * pi * f0 * std::sqrt (r2) / sr;
            if (w > 0.9 * pi) break;
            const double rad = std::exp (-s0 * (1 + hf * (r2 - 1)) / sr); auto q = (size_t) count++;
            c[q] = (float) (2 * rad * std::cos (w)); d[q] = (float) (-rad * rad);
            g[q] = mol->V[(size_t) (i * m + k)] * mol->V[(size_t) (o * m + k)]; a[q] = b[q] = 0;
        }
    }
    float tickModal()
    {
        const float F = (float) pulse (age / sr);
        float* __restrict x = a.data(); float* __restrict y = b.data(); const float* C = c.data(); const float* Dd = d.data(); const float* G = g.data();
        for (int k = 0; k < count; ++k) { const float t = C[k] * x[k] + Dd[k] * y[k] + F * G[k]; y[k] = x[k]; x[k] = t; }
        float s = 0;
        {
           #if defined (__clang__)
            #pragma clang fp reassociate(on)
           #endif
            for (int k = 0; k < count; ++k) s += x[k];
        }
        return s;
    }

    //== Mass-spring ==
    void startSprings (double f0)
    {
        os = springSteps (*mol, f0, sr);
        const double k = 1.0 / (sr * os), sk = s0 * k, w = 2 * pi * f0 * k;
        // Exact tuning of the lowest mode, damping included.
        const double mu2 = (2 - 2 * sk - 2 * std::sqrt (1 - 2 * sk) * std::cos (w)) / mol->lam[0];
        double db = s0 * hf / mol->lam[0] * k, da = s0 * (1 - hf) * k;
        db = std::min (db, std::max (0.0, (3.7 - mu2 * mol->lamMax) / 4 - da) / mol->lamMax);  // stability limit
        db = std::min (db, 0.45 / mol->lamMax);
        kL = (float) (mu2 + 2 * db); kLp = (float) (2 * db); kD = (float) (2 * da);
        std::fill_n (a.begin(), mol->n, 0.f); std::fill_n (b.begin(), mol->n, 0.f); std::fill_n (d.begin(), mol->n, 0.f);
        std::fill_n (c.begin(), mol->n, 0.f); sub = 0;
    }
    float tickSprings()
    {
        const int n = mol->n; const int* fst = mol->first.data(); const int* dst = mol->dst.data();
        const float* K = mol->k.data(); const float* M = mol->mass.data();
        for (int s = 0; s < os; ++s, ++sub)
        {
            // a = position, b = movement per step, c = previous network force. L(u) = pull from the neighbours / mass.
            // Storing movement rather than the previous position keeps float rounding from building up.
            const float F = (float) (pulse (sub / (sr * os)) / ((double) os * os));
            float* u = a.data(); float* __restrict v = b.data(); float* Lp = c.data(); float* L = d.data();
            for (int j = 0; j < n; ++j)
            {
                float sum = 0; for (int q = fst[j]; q < fst[j + 1]; ++q) sum += K[q] * (u[j] - u[dst[q]]);
                L[j] = sum / M[j];
            }
            const float mean = F / mol->massTotal; // no net push, so the molecule rings instead of drifting away
            for (int j = 0; j < n; ++j) v[j] += kLp * Lp[j] - kL * L[j] - kD * v[j] - mean;
            v[i] += F / M[i];
            for (int j = 0; j < n; ++j) u[j] += v[j];
            std::swap (c, d);
        }
        return a[(size_t) o];
    }

    //== Waveguide ==
    void startWaveguide (double f0)
    {
        // The network runs at its own clock, chosen so a whole number of ticks per bond gives exact tuning.
        const double th = mol->theta (0);
        D = std::clamp ((int) std::ceil (th * sr / (2 * pi * f0)), 2, ringSize - 4);
        const double rate = D * 2 * pi * f0 / th; ticks = rate / sr; tickLen = 1 / rate;
        const double w1 = 2 * pi * f0 / rate, hop = D / rate;
        gain = (float) std::exp (-s0 * (1 - hf) * hop);
        fir = (float) std::min (0.25, s0 * hf * hop / (w1 * w1));  // linear-phase lowpass, never above unity gain
        const auto row = (size_t) (mol->n * (mol->slots + 1)); // only the last D + 2 rows are read before being written
        std::fill_n (ring.begin() + (long) (row * (size_t) (ringSize - D - 2)), row * (size_t) (D + 2), 0.f);
        w = 0; phase = 0; integ = 0; hist.fill (0);
    }
    template <int slots> float networkTick()
    {
        const int n = mol->n, B = n * slots, E = B + n; /* bonds, then one stub per atom */ const int mask = ringSize - 1;
        const float* r0 = ring.data() + (size_t) ((w - D + 1) & mask) * (size_t) E;
        const float* r1 = ring.data() + (size_t) ((w - D) & mask) * (size_t) E;
        const float* r2 = ring.data() + (size_t) ((w - D - 1) & mask) * (size_t) E;
        float* now = ring.data() + (size_t) (w & mask) * (size_t) E;
        const int* from = mol->from.data();
        const float mid = gain * (1 - 2 * fir), side = gain * fir;
        const float F = (float) (pulse (w * tickLen) / ticks * D * 0.5); // D/2: each bond only passes the strike on once per D ticks
        const float mean = F / mol->massTotal, kick = F / mol->mass[(size_t) i];
        const float* share = mol->share.data(); const float* stub = mol->stub.data();
        float result = 0;
        float* __restrict x = in.data();
        for (int q = 0; q < E; ++q) x[q] = mid * r1[q] + side * (r0[q] + r2[q]);
        for (int j = 0; j < n; ++j)
        {
            const int* f = from + j * slots; const float* w = share + j * slots; float y[slots];
            for (int q = 0; q < slots; ++q) y[q] = x[f[q]];
            float sum = stub[j] * x[B + j]; for (int q = 0; q < slots; ++q) sum += w[q] * y[q];
            const float vel = 2 * sum + (j == i ? kick : 0.f) - mean;
            for (int q = 0; q < slots; ++q) now[j * slots + q] = vel - y[q];
            now[B + j] = vel - x[B + j];
            if (j == o) result = vel;
        }
        ++w;
        // Junctions carry velocity; integrate to displacement to match the other two methods.
        integ = integ * (float) (1 - 60 * tickLen) + result * (float) (1 / ticks);
        return integ;
    }
    float tickWaveguide()
    {
        for (phase += ticks; phase >= 1; phase -= 1) { hist[0] = hist[1]; hist[1] = hist[2]; hist[2] = hist[3]; hist[3] = mol->slots == 4 ? networkTick<4>() : networkTick<Molecule::maxSlots>(); }
        const float x = (float) phase, c0 = hist[1], c1 = .5f * (hist[2] - hist[0]);
        const float c2 = hist[0] - 2.5f * hist[1] + 2 * hist[2] - .5f * hist[3], c3 = .5f * (hist[3] - hist[0]) + 1.5f * (hist[1] - hist[2]);
        return ((c3 * x + c2) * x + c1) * x + c0;
    }

    const Molecule* mol = nullptr;
    std::vector<float> a, b, c, d, g, ring, in;
    std::array<float, 4> hist {};
    double sr = 48000, s0 = 1, hf = 0, pulseSeconds = 0.001, ticks = 1, tickLen = 0, phase = 0;
    float level = 0, kL = 0, kLp = 0, kD = 0, gain = 1, fir = 0, integ = 0;
    int method = 0, i = 0, o = 0, count = 0, os = 1, D = 2;
    long w = 0, sub = 0, quiet = 0;
};

class Synth
{
public:
    static constexpr int numVoices = 6;
    static constexpr double cpuBudget = 0.6; // of one core, across all voices
    void prepare (double sampleRate)
    {
        sr = sampleRate;
        for (auto& v : voices) { v.allocate(); v.stop(); }
        declick = 0;
    }
    double noteOn (const Molecule& m, const Settings& s, int note, float velocity)
    {
        double f0 = 440.0 * std::pow (2.0, (note - 69) / 12.0), share = Voice::cost (m, s.method, f0, sr);
        while (share > cpuBudget && f0 > 30) { f0 *= 0.5; share = Voice::cost (m, s.method, f0, sr); } // too costly to run: play it an octave down
        for (;;)
        {
            Voice* free = nullptr; Voice* oldest = nullptr; double used = share;
            for (auto& x : voices) { if (! x.active()) free = &x; else { used += x.share; if (! oldest || x.age > oldest->age) oldest = &x; } }
            if (free != nullptr && (used <= cpuBudget || oldest == nullptr)) { free->start (m, s, f0, velocity, sr); free->share = share; return f0; }
            declick += oldest->last; oldest->stop(); // fade out what the stolen voice was doing
        }
    }
    void render (float* out, int num)
    {
        std::fill_n (out, num, 0.f);
        for (auto& v : voices) if (v.active()) v.render (out, num);
        for (int k = 0; k < num; ++k) { out[k] += declick; declick *= 0.99f; }
    }
    void reset() { for (auto& v : voices) v.stop(); declick = 0; }
    std::array<Voice, numVoices> voices;
private:
    double sr = 48000; float declick = 0;
};
}
