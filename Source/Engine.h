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
enum Excitation { Hit, Noise, Bow };

struct Molecule
{
    int n = 0, e = 0, m = 0;                 // atoms, directed bonds, modes
    std::vector<int> src, dst, rev, first;   // directed bonds sorted by src; rev = the opposite direction
    std::vector<int> element;                // C H N O S P, then the rest of the list in PdbLoader.h
    std::vector<char> weak;                  // hydrogen bonds, drawn thinner
    std::vector<char> link;                  // cross-links that the fold control loosens: hydrogen bonds and sulphur bridges
    std::vector<float> weakShare;            // for each mode, how much of its stretching is in weak links, 0..1
    float fold = 1;
    bool folds() const { return std::find (link.begin(), link.end(), 1) != link.end(); }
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
        weak.resize ((size_t) e); link.resize ((size_t) e);
        for (size_t q = 0; q < (size_t) e; ++q) { weak[q] = realStrength[q] < 0.1f; link[q] = weak[q] || (element[(size_t) src[q]] == 4 && element[(size_t) dst[q]] == 4); }
        if (realAtoms) p = second;
        get (mass, (size_t) n); get (k, (size_t) e); get (lam, (size_t) m); get (V, (size_t) n * m);
        connect();
    }
    // Works out everything that follows from the atoms, bonds and modes.
    void connect()
    {
        static std::atomic<uint64_t> counter { 0 }; id = ++counter;
        weakShare.assign ((size_t) m, 0.f);
        for (size_t q = 0; q < (size_t) e; ++q) if (weak[q]) { const float *a = V.data() + (size_t) src[q] * (size_t) m, *b = V.data() + (size_t) dst[q] * (size_t) m; for (size_t j = 0; j < (size_t) m; ++j) weakShare[j] += k[q] * (a[j] - b[j]) * (a[j] - b[j]) / (2 * lam[j]); }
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
    int excitation = Hit;
    float strike = 0.12f, listen = 1.0f;  // position along the molecule, 0..1
    float listenRight = -1;               // second listening point for the right channel; negative: the same as listen
    float decay = 1.5f;                   // seconds for the fundamental to fall 60 dB
    float damping = 0.1f;                 // 0..1, how much faster high overtones die
    float hardness = 0.5f;                // 0 soft mallet .. 1 hard hammer
    // 0: listen to how far the atom moves, and fade every vibration alike. 1: listen to how fast it moves, which brings out the
    // overtones, and fade those that stretch weak links sooner (resonators only; the other methods have one fade for the whole network).
    float character = 0;
    bool allowBank = true;                // false: always simulate directly, whatever it costs (for tests)
    int octaves = 0;                      // shifts the note, for tuning by size
};

// Shared by the sound and the picture.
inline double strikeSeconds (float hardness, double f0) { return std::min (0.004 * std::pow (0.03, (double) hardness), 0.8 / f0); } // never longer than the note's own cycle
inline double strikeSpectrum (double x) // raised-cosine pulse, x = frequency * length
{
    return std::abs (x) < 1e-6 ? 1.0 : std::abs (x - 1) < 1e-4 ? 0.5 : std::sin (pi * x) / (pi * x * (1 - x * x));
}
// Bowing is a train of small pushes at the note's pitch, like a string slipping under a bow at a steady rate (not a friction
// simulation). This is how strongly one vibration answers one overtone of it. w, wh, s: vibration, overtone and fade, per sample.
inline std::array<double, 2> bowed (double w, double wh, double s)
{
    const double re = 4 * (std::pow (std::sin (w / 2), 2) - std::pow (std::sin (wh / 2), 2)), im = 2 * s * std::sin (wh), d = re * re + im * im + 1e-30; return { re / d, -im / d };
}
inline double fadeRate (const Settings& s, double r2) { return 6.91 / std::max (0.02f, s.decay) * (1 + s.damping * s.damping * (r2 - 1)); } // r2 = (mode / lowest mode)^2

class Voice
{
public:
    void allocate()
    {
        constexpr int maxAtoms = Molecule::maxAtoms;
        for (auto* v : { &a, &b, &c, &d, &g, &h }) v->assign ((size_t) maxResonators, 0);
        ring.assign ((size_t) ringRoom, 0);
        in.assign ((size_t) (maxAtoms * (Molecule::maxSlots + 1)), 0);
    }
    bool active() const { return mol != nullptr; }
    void stop() { mol = nullptr; last = lastR = 0; held = false; }
    void release() { if (held) { held = false; releasedAt = age / sr; } }
    const Molecule* molecule() const { return mol; }
    bool isHeld() const { return held; }
    int note = -1;

    void start (const Molecule& molecule, const Settings& s, double f0, float velocity, double sampleRate, bool useBank, uint32_t randomSeed = 1)
    {
        mol = &molecule; method = s.method; bank = useBank || method == Modal; sr = sampleRate; age = 0; last = lastR = 0; quiet = 0; excitation = s.excitation; held = excitation == Bow; releasedAt = 1e9; period = 1 / f0; seed = randomSeed * 2654435761u | 1u; noiseOld = noiseNew = noiseLow = 0;
        i = mol->atomAt (s.strike); o = mol->atomAt (s.listen); o2 = s.listenRight < 0 ? o : mol->atomAt (s.listenRight);
        s0 = fadeRate (s, 1); hf = s.damping * s.damping;
        character = s.character; slope = 1 / (2 * std::sin (pi * f0 / sr)); before = beforeR = 0;
        // Strike: a raised-cosine force pulse. Harder = shorter.
        pulseSeconds = strikeSeconds (s.hardness, f0);
        noiseCoeff = 1 - std::exp (-2 * pi * std::min (0.45 * sr, 400 * std::pow (45.0, (double) s.hardness)) / sr); // hardness: 400 Hz to 18 kHz
        swell = std::min (2.5, 1 / (1 - std::exp (-s0 * swellSeconds))); // push harder at first, so slow-ringing molecules still speak promptly, but not so hard that the high overtones screech
        level = velocity * normalise (f0, o); levelR = o2 == o ? level : velocity * normalise (f0, o2);
        if (bank) startModal (f0); else if (method == MassSpring) startSprings (f0); else startWaveguide (f0);
    }

    void render (float* out, float* right, int num)
    {
        float peak = 0;
        for (int k = 0; k < num; ++k)
        {
            if (excitation == Noise) nextNoise();
            float y = bank ? tickModal() : method == MassSpring ? tickSprings() : tickWaveguide();
            const float yr = other; last = shape (y, before) * level; lastR = o2 == o ? last : shape (yr, beforeR) * levelR;
            out[k] += last; if (right != nullptr) right[k] += lastR; peak = std::max (peak, std::max (std::abs (last), std::abs (lastR))); ++age;
        }
        quiet = peak < 1.0e-5f ? quiet + num : 0;
        if ((! held && quiet > sr * 0.1 && age > sr * 0.1) || ! std::isfinite (peak)) stop();
    }
    float last = 0, lastR = 0;
    long age = 0;
    int stepsPerSample() const { return bank ? 1 : method == MassSpring ? os : method == Waveguide ? (int) std::ceil (ticks) : 1; }

    // How a note will be made, and roughly what share of a CPU core it takes (measured on Apple silicon). Mass-spring and waveguide
    // notes too heavy to simulate directly are played by an equivalent bank of resonators instead, so that chords always fit.
    struct Plan { bool bank = true; double share = 0; };
    static constexpr double noteBudget = 0.07; static constexpr int maxResonators = 3000;
    static int resonatorLimit (double sr) { return std::min (maxResonators, (int) (noteBudget / (sr * 0.5e-9))); }
    static Plan plan (const Molecule& m, int method, double f0, double sr, bool allowBank)
    {
        if (method == Modal) return { true, m.m * sr * 0.5e-9 };
        double direct = m.e * sr * springSteps (m, f0, sr) * 0.7e-9, count = m.m;
        if (method == Waveguide)
        {
            const double th = m.theta (0), delay = std::max (2.0, std::ceil (th * sr / (2 * pi * f0))); direct = m.n * delay * 2 * pi * f0 / th * 2.2e-9;
            count = std::min ((double) resonatorLimit (sr), m.m * 0.9 * th * sr / (2 * pi * f0)); if (ringRows ((int) delay) * m.n * (m.slots + 1) > ringRoom) direct = 1e9;
        }
        const double bank = count * sr * 0.5e-9; return allowBank && direct > noteBudget && bank < direct ? Plan { true, bank } : Plan { false, direct };
    }
    double share = 0;

    static int springSteps (const Molecule& m, double f0, double sr)
    {
        const double ratio = m.lamMax / m.lam[0]; int n = 1;
        while (n < 64 && 4 * std::pow (std::sin (std::min (pi / 2, pi * f0 / (sr * n))), 2) * ratio >= 3.2) ++n;
        return n;
    }
    static constexpr int ringRoom = 1 << 19; // floats
    static int ringRows (int delay) { int r = 8; while (r < delay + 4) r *= 2; return r; } // power of two
    float shape (float y, float& prev) const { const float d = y - prev; prev = y; return y + character * ((float) slope * d - y); }
    double shapeGain (double w) const { return std::hypot (1 - character, character * slope * 2 * std::sin (std::min (w, pi) / 2)); }
    // How much sooner or later than usual a vibration fades, from how much it stretches weak links. 1 for the lowest.
    double looseness (int k) const { auto x = [this] (int j) { return 0.2 + mol->weakShare[(size_t) j]; }; return method != Modal ? 1.0 : std::pow (std::clamp (x (k) / x (0), 0.25, 4.0), (double) character); }
    static constexpr double swellSeconds = 0.2, burstSeconds = 0.05;
    double pulse (double t) const { return t < pulseSeconds ? 0.5 - 0.5 * std::cos (2 * pi * t / pulseSeconds) : 0.0; }
    // The push on the struck atom at time t. part: how far through the current output sample (0..1), for the noise.
    double push (double t, double part) const
    {
        if (excitation == Hit) return pulse (t);
        if (excitation == Noise) return noiseOld + part * (noiseNew - noiseOld);
        const double fadeOut = t < releasedAt ? 1.0 : 1 - (t - releasedAt) / 0.02; if (fadeOut <= 0) return 0;
        const double fadeIn = std::min (1.0, t / 0.01), extra = t < swellSeconds ? swell : 1 + (swell - 1) * std::max (0.0, 1 - (t - swellSeconds) / 0.01);
        return (pulse (std::fmod (t, period)) - 0.5 * pulseSeconds / period) * fadeIn * fadeOut * extra; // no steady push, only the changing part
    }
    void nextNoise()
    {
        seed ^= seed << 13; seed ^= seed >> 17; seed ^= seed << 5; const double t = age / sr, white = t < burstSeconds * 8 ? (seed / 2147483648.0 - 1) * std::exp (-t / burstSeconds) : 0;
        noiseLow += noiseCoeff * (white - noiseLow); noiseOld = noiseNew; noiseNew = noiseLow;
    }

    // Estimated loudness from the modes, so every molecule / method / note comes out at a similar level.
    float normalise (double f0, int o) const
    {
        const bool wg = method == Waveguide; const int m = mol->m;
        const float* Vi = mol->V.data() + i * m; const float* Vo = mol->V.data() + o * m;
        const double w1 = 2 * pi * f0 / sr;
        double sum = 0, floor = 0;
        // Calls use (mode, frequency) for every vibration we can hear. In the waveguide each one repeats higher up, as the bonds' own echoes.
        const double top = 0.9 * pi, th0 = wg ? mol->theta (0) : 1; auto each = [&] (bool echoes, auto use)
        {
            for (int k = 0; k < m; ++k)
            {
                const double w = w1 * (wg ? mol->theta (k) / th0 : std::sqrt (mol->lam[(size_t) k] / mol->lam[0])); if (w > top) break; use (k, w);
                if (echoes) for (double lap = 2 * pi * w1 / th0, x = lap; x - w <= top; x += lap) { use (k, x - w); if (x + w <= top) use (k, x + w); }
            }
        };
        auto fade = [&] (int k) { return s0 * (1 + hf * (mol->lam[(size_t) k] / mol->lam[0] - 1)) * looseness (k); };
        if (excitation == Bow)
        {
            const bool echoes = wg && m * top * th0 / (pi * w1) < 6000; // only where there are few enough to add up quickly
            std::array<double, 25> re {}, im {}, at {}, loss {}; int count = 0; for (int h = 1; h <= 24 && h * w1 < top; ++h) { count = h; at[(size_t) h] = 4 * std::pow (std::sin (h * w1 / 2), 2); loss[(size_t) h] = 2 * std::sin (h * w1) / sr; }
            each (echoes, [&] (int k, double w)
            {
                const double own = 4 * std::pow (std::sin (w / 2), 2), f = fade (k), v = Vi[k] * Vo[k] * (w > 1.5 * w1 * std::sqrt (mol->lam[(size_t) k] / mol->lam[0]) && wg ? w1 / w : 1.0);
                for (size_t h = 1; h <= (size_t) count; ++h) { const double a = own - at[h], b = loss[h] * f, d = a * a + b * b + 1e-30; re[h] += v * a / d; im[h] -= v * b / d; }
            });
            for (int h = 1; h <= count; ++h) { const auto q = (size_t) h; const double F = pulseSeconds * f0 * strikeSpectrum (h * f0 * pulseSeconds); sum += F * F * (re[q] * re[q] + im[q] * im[q]) * std::pow (shapeGain (h * w1), 2); if (h == 1) floor = std::pow (F / (loss[1] * fade (0) + 1e-30) / mol->massTotal, 2); }
            return (float) (0.2 / std::sqrt (std::max (sum, 0.05 * floor) + 1e-30));
        }
        each (wg, [&] (int k, double w)
        {
            // Noise: the typical size of a random burst at this frequency, after its lowpass, less what fades during the burst
            const double c1 = 1 - noiseCoeff, G = excitation == Noise ? std::sqrt (sr / 6 / (1 / burstSeconds + fade (k)) * noiseCoeff * noiseCoeff / (1 + c1 * c1 - 2 * c1 * std::cos (w))) : pulseSeconds * sr * 0.5 * strikeSpectrum (w * sr / (2 * pi) * pulseSeconds);
            const double q = G * shapeGain (w) / (wg ? w : std::sin (w)); sum += std::pow (Vi[k] * Vo[k] * q, 2.0); floor += std::pow (q / mol->massTotal, 2.0);
        });
        return (float) (0.2 / std::sqrt (std::max (sum, 0.05 * floor) + 1e-30)); // floor: don't boost near-silent positions
    }

    //== Modal ==
    void startModal (double f0)
    {
        count = 0; const int m = mol->m, most = std::min (maxResonators, std::max (m, resonatorLimit (sr)));
        const double w1 = 2 * pi * f0 / sr, top = 0.9 * pi; auto add = [&] (int k, double w, double fadePerSample, double size)
        {
            if (count >= most) return; const auto q = (size_t) count++; const double rad = std::exp (-fadePerSample); c[q] = (float) (2 * rad * std::cos (w)); d[q] = (float) (-rad * rad); a[q] = b[q] = 0;
            const auto kk = (size_t) k, mm = (size_t) m; const float in = mol->V[(size_t) i * mm + kk] * (float) size; g[q] = in * mol->V[(size_t) o * mm + kk]; h[q] = in * mol->V[(size_t) o2 * mm + kk];
        };
        if (method != Waveguide)
        {
            const int steps = method == MassSpring ? springSteps (*mol, f0, sr) : 0; const double s1 = steps > 0 ? std::sin (w1 / (2 * steps)) : 0; // stepping through time bends mass-spring's high overtones slightly
            for (int k = 0; k < m; ++k) { const double r2 = mol->lam[(size_t) k] / mol->lam[0], r = std::sqrt (r2), w = steps > 0 ? 2 * steps * std::asin (std::min (1.0, s1 * r)) : w1 * r; if (w > top) break; add (k, w, s0 * (1 + hf * (r2 - 1)) * looseness (k) / sr, 1); }
            return;
        }
        // The waveguide's own vibrations: each repeats higher up as the bonds' echoes, and fades as its delay lines and filter would make it.
        const double th = mol->theta (0), delay = std::max (2.0, std::ceil (th / w1)), perSample = delay * w1 / th, hop = delay / (perSample * sr), wt = w1 / perSample, lap = 2 * pi * w1 / th;
        const double soft = std::min (0.25, s0 * hf * hop / (wt * wt)), steady = s0 * hop - soft * wt * wt; auto echo = [&] (int k, double w)
        {
            const double kept = 1 - 2 * soft * (1 - std::cos (w / perSample)); if (kept < 1e-3) return; // gone at once
            const double leak = 60 / sr; add (k, w, (steady - std::log (kept)) / (hop * sr), std::sin (w) / std::hypot (w, leak));
        };
        for (double base = 0; base - pi * w1 / th < top && count < most; base += lap) // lowest frequencies first, in case there are too many
        {
            if (base > 0) for (int k = m; --k >= 0;) if (const double w = base - w1 * mol->theta (k) / th; w <= top) echo (k, w);
            for (int k = 0; k < m; ++k) { const double w = base + w1 * mol->theta (k) / th; if (w > top) break; echo (k, w); }
        }
    }
    float tickModal()
    {
        const float F = (float) push (age / sr, 1);
        float* __restrict x = a.data(); float* __restrict y = b.data(); const float* C = c.data(); const float* Dd = d.data(); const float* G = g.data(); const float* H = h.data();
        for (int k = 0; k < count; ++k) { const float t = C[k] * x[k] + Dd[k] * y[k] + F; y[k] = x[k]; x[k] = t; }
        float s = 0, s2 = 0;
        {
           #if defined (__clang__)
            #pragma clang fp reassociate(on)
           #endif
            for (int k = 0; k < count; ++k) s += x[k] * G[k];
            if (o2 != o) for (int k = 0; k < count; ++k) s2 += x[k] * H[k];
        }
        other = s2; return s;
    }

    //== Mass-spring ==
    void startSprings (double f0)
    {
        os = springSteps (*mol, f0, sr); const double lamMax = mol->lamMax;
        const double k = 1.0 / (sr * os), sk = s0 * k, w = 2 * pi * f0 * k;
        // Exact tuning of the lowest mode, damping included.
        const double mu2 = (2 - 2 * sk - 2 * std::sqrt (1 - 2 * sk) * std::cos (w)) / mol->lam[0];
        double db = s0 * hf / mol->lam[0] * k, da = s0 * (1 - hf) * k;
        db = std::min (db, std::max (0.0, (3.7 - mu2 * lamMax) / 4 - da) / lamMax);  // stability limit
        db = std::min (db, 0.45 / lamMax);
        da += std::max (0.0, sk - da - db * mol->lam[0]); // whatever the limits took from the lowest vibration's fade is made up evenly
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
            const float F = (float) (push (sub / (sr * os), (s + 1.0) / os) / ((double) os * os));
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
        other = a[(size_t) o2]; return a[(size_t) o];
    }

    //== Waveguide ==
    void startWaveguide (double f0)
    {
        // The network runs at its own clock, chosen so a whole number of ticks per bond gives exact tuning.
        const double th = mol->theta (0);
        D = std::max ((int) std::ceil (th * sr / (2 * pi * f0)), 2); rows = ringRows (D);
        const double rate = D * 2 * pi * f0 / th; ticks = rate / sr; tickLen = 1 / rate;
        const double w1 = 2 * pi * f0 / rate, hop = D / rate;
        fir = (float) std::min (0.25, s0 * hf * hop / (w1 * w1));  // linear-phase lowpass, never above unity gain
        gain = (float) std::exp (-(s0 * hop - fir * w1 * w1));      // the rest of the fundamental's fade, so low notes end on time too
        const auto row = (size_t) (mol->n * (mol->slots + 1)); // only the last D + 2 rows are read before being written
        std::fill_n (ring.begin() + (long) (row * (size_t) (rows - D - 2)), row * (size_t) (D + 2), 0.f);
        w = 0; phase = 0; integ = integ2 = 0; hist.fill (0); hist2.fill (0);
    }
    template <int slots> float networkTick()
    {
        const int n = mol->n, B = n * slots, E = B + n; /* bonds, then one stub per atom */ const int mask = rows - 1;
        const float* r0 = ring.data() + (size_t) ((w - D + 1) & mask) * (size_t) E;
        const float* r1 = ring.data() + (size_t) ((w - D) & mask) * (size_t) E;
        const float* r2 = ring.data() + (size_t) ((w - D - 1) & mask) * (size_t) E;
        float* now = ring.data() + (size_t) (w & mask) * (size_t) E;
        const int* from = mol->from.data();
        const float mid = gain * (1 - 2 * fir), side = gain * fir;
        const float F = (float) (push (w * tickLen, std::clamp (w * tickLen * sr - (double) age, 0.0, 1.0)) / ticks * D * 0.5); // D/2: each bond only passes the strike on once per D ticks
        const float mean = F / mol->massTotal, kick = F / mol->mass[(size_t) i];
        const float* share = mol->share.data(); const float* stub = mol->stub.data();
        float result = 0, result2 = 0;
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
            if (j == o2) result2 = vel;
        }
        ++w;
        // Junctions carry velocity; integrate to displacement to match the other two methods.
        integ = integ * (float) (1 - 60 * tickLen) + result * (float) (1 / ticks);
        integ2 = integ2 * (float) (1 - 60 * tickLen) + result2 * (float) (1 / ticks);
        return integ;
    }
    float tickWaveguide()
    {
        for (phase += ticks; phase >= 1; phase -= 1) 
        {
            for (auto* p : { &hist, &hist2 }) std::copy (p->begin() + 1, p->end(), p->begin());
            hist[3] = mol->slots == 4 ? networkTick<4>() : networkTick<Molecule::maxSlots>(); hist2[3] = integ2;
        }
        if (o2 != o) other = between (hist2, (float) phase);
        return between (hist, (float) phase);
    }
    static float between (const std::array<float, 4>& hist, float x)
    {
        const float c0 = hist[1], c1 = .5f * (hist[2] - hist[0]);
        const float c2 = hist[0] - 2.5f * hist[1] + 2 * hist[2] - .5f * hist[3], c3 = .5f * (hist[3] - hist[0]) + 1.5f * (hist[1] - hist[2]);
        return ((c3 * x + c2) * x + c1) * x + c0;
    }

    const Molecule* mol = nullptr;
    std::vector<float> a, b, c, d, g, h, ring, in;
    std::array<float, 4> hist {}, hist2 {};
    double sr = 48000, s0 = 1, hf = 0, pulseSeconds = 0.001, ticks = 1, tickLen = 0, phase = 0;
    float level = 0, kL = 0, kLp = 0, kD = 0, gain = 1, fir = 0, integ = 0, integ2 = 0, other = 0, levelR = 0, character = 0, before = 0, beforeR = 0;
    double slope = 1, period = 1, releasedAt = 0, swell = 1, noiseOld = 0, noiseNew = 0, noiseLow = 0, noiseCoeff = 1;
    uint32_t seed = 1; bool held = false; int excitation = Hit, o2 = 0;
    int method = 0, i = 0, o = 0, count = 0, os = 1, D = 2, rows = 8; bool bank = true;
    long w = 0, sub = 0, quiet = 0;
};

class Synth
{
public:
    static constexpr int numVoices = 16;
    static constexpr double cpuBudget = 0.6; // of one core, across all voices
    void prepare (double sampleRate)
    {
        sr = sampleRate;
        for (auto& v : voices) { v.allocate(); v.stop(); }
        declick = declickR = 0; notes = 0; pedal = false;
    }
    double noteOn (const Molecule& m, const Settings& s, int note, float velocity)
    {
        double f0 = 440.0 * std::pow (2.0, (note - 69) / 12.0 + s.octaves), share = 0; auto plan = Voice::plan (m, s.method, f0, sr, s.allowBank);
        while (plan.share > cpuBudget && f0 > 30) { f0 *= 0.5; plan = Voice::plan (m, s.method, f0, sr, s.allowBank); } // only possible when the bank is not allowed
        share = plan.share;
        for (;;)
        {
            Voice* free = nullptr; Voice* oldest = nullptr; double used = share;
            for (auto& x : voices) { if (! x.active()) free = &x; else { used += x.share; if (! oldest || x.age > oldest->age) oldest = &x; } }
            if (free != nullptr && (used <= cpuBudget || oldest == nullptr)) { free->start (m, s, f0, velocity, sr, plan.bank, ++notes); free->share = share; free->note = note; return f0; }
            declick += oldest->last; declickR += oldest->lastR; end (*oldest); oldest->stop(); // fade out what the stolen voice was doing
        }
    }
    // Only bowed notes last as long as the key (or pedal) is down; the others are left to ring.
    void noteOff (int note) { for (auto& v : voices) if (v.active() && v.note == note) { if (pedal) v.note = waiting + note; else end (v); } }
    void setPedal (bool down) { pedal = down; if (! down) for (auto& v : voices) if (v.active() && v.note >= waiting) end (v); }
    void releaseAll() { pedal = false; for (auto& v : voices) end (v); }
    bool uses (const Molecule* m) const { for (auto& v : voices) if (v.molecule() == m) return true; return false; }
    void render (float* out, int num) { render (out, nullptr, num); }
    void render (float* out, float* right, int num)
    {
        std::fill_n (out, num, 0.f); if (right != nullptr) std::fill_n (right, num, 0.f);
        for (auto& v : voices) if (v.active()) v.render (out, right, num);
        for (int k = 0; k < num; ++k) { out[k] += declick; declick *= 0.99f; if (right != nullptr) right[k] += declickR; declickR *= 0.99f; }
    }
    void reset() { for (auto& v : voices) { end (v); v.stop(); } declick = declickR = 0; }
    std::array<int, 32> ended {}; int numEnded = 0; // bowed notes that have just finished, for the picture; whoever reads them sets numEnded to 0
    std::array<Voice, numVoices> voices;
private:
    void end (Voice& v) { if (v.isHeld() && numEnded < (int) ended.size()) ended[(size_t) numEnded++] = v.note % waiting; v.release(); }
    static constexpr int waiting = 1000; // added to a note's number while the pedal holds it
    double sr = 48000; float declick = 0, declickR = 0; uint32_t notes = 0; bool pedal = false;
};
}
