// Molecular synth engine (no JUCE). One bond network, three ways of making it sound:
//   Modal      - the network's natural vibrations, solved in advance and played as resonators
//   MassSpring - atoms are masses, bonds are springs, stepped in time (finite differences)
//   Waveguide  - bonds are tubes tuned to the note, joined at the atoms, so the molecule's vibrations gather round every harmonic
#pragma once
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <utility>
#include <vector>

namespace mol
{
constexpr double pi = 3.14159265358979323846;
enum Method { Modal, MassSpring, Waveguide };
enum Excitation { Hit, Noise, Bow, Blow };
inline bool lasts (int excitation) { return excitation == Bow || excitation == Blow; } // sounds for as long as the key is held

struct Molecule
{
    int n = 0, e = 0, m = 0;                 // atoms, directed bonds, modes
    std::vector<int> src, dst, first;        // directed bonds sorted by src
    std::vector<int> element;                // C H N O S P, then the rest of the list in PdbLoader.h
    std::vector<char> weak;                  // hydrogen bonds, drawn thinner
    std::vector<char> link;                  // cross-links that the fold control loosens: hydrogen bonds and sulphur bridges
    std::vector<float> weakShare;            // for each mode, how much of its stretching is in weak links, 0..1
    float fold = 1;
    std::vector<float> heavy;                // how far each atom has been swapped for a heavier isotope, 0..1; empty: not at all
    bool folds() const { return std::find (link.begin(), link.end(), 1) != link.end(); }
    std::vector<float> xyz, mass, k, lam, V; // k = bond strengths; V is [atom * m + mode]
    float lamMax = 0, massTotal = 0;
    static constexpr int maxAtoms = 700, maxSlots = 6; // most atoms, and most bonds to one atom
    uint64_t id = 0;                         // different for every molecule loaded
    // Waveguide: how far a vibration advances along one tube, 0..pi. This is what a network of tubes meeting at the atoms gives,
    // with atoms heavier than their share of bonds padded by a tube to themselves.
    float c = 1;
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
    float width = 0;                      // 0: strike one atom .. 1: a broad mallet that pushes a whole region at once
    float pull = 0;                       // 0: the molecule's own overtones .. 1: each moved onto the nearest true harmonic
    float temperature = 0;                // 0: still .. 1: every overtone wanders in pitch, and notes fade three times as fast
    float drift = 0;                      // 0: listen from fixed points .. 1: the listening points swap places and back four times a second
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
// Width: every atom near the struck one takes a share of the push, falling off with distance through space. The shares add up to 1.
inline float strikeReach (float width) { return 0.45f * width; } // the molecule's own radius is 1
inline void strikeShares (const Molecule& m, int atom, float width, std::vector<float>& share)
{
    share.assign ((size_t) m.n, 0.f); share[(size_t) atom] = 1; const float reach = strikeReach (width); if (reach < 0.001f) return;
    const float* at = &m.xyz[3 * (size_t) atom]; float sum = 0;
    for (size_t j = 0; j < (size_t) m.n; ++j) { float d2 = 0; for (size_t c = 0; c < 3; ++c) { const float d = m.xyz[3 * j + c] - at[c]; d2 += d * d; } const float x = std::exp (-0.5f * d2 / (reach * reach)); share[j] = x > 0.01f ? x : 0.f; sum += share[j]; }
    for (float& x : share) x /= sum;
}
// How strongly such a push drives each vibration.
inline void strikeModes (const Molecule& m, const std::vector<float>& share, std::vector<float>& drive)
{
    const auto mm = (size_t) m.m; drive.assign (mm, 0.f); float* __restrict to = drive.data();
    for (size_t j = 0; j < (size_t) m.n; ++j) if (const float x = share[j]; x > 0) { const float* v = m.V.data() + j * mm; for (size_t k = 0; k < mm; ++k) to[k] += x * v[k]; }
}
inline double pulled (double ratio, double pull) { return pull <= 0 ? ratio : ratio * std::pow (std::max (1.0, std::round (ratio)) / ratio, pull); } // ratio: overtone / lowest
// Drift: the listeners walk along the bonds between their two points, by the shortest way. A sheet has many equally short ways, so of
// those this takes the one that keeps closest to a straight line. Makes no allocations once reserved.
struct PathFinder
{
    std::vector<int> path, next, hops, queue; std::vector<float> cost;
    void reserve (size_t n) { for (auto* v : { &path, &next, &hops, &queue }) v->reserve (n); cost.reserve (n); }
    void find (const Molecule& m, int a, int b)
    {
        const auto n = (size_t) m.n; next.assign (n, -1); hops.assign (n, -1); cost.assign (n, 0.f); queue.clear(); path.clear(); const float *A = &m.xyz[3 * (size_t) a], *B = &m.xyz[3 * (size_t) b]; float along[3], len2 = 1e-12f; for (size_t c = 0; c < 3; ++c) { along[c] = B[c] - A[c]; len2 += along[c] * along[c]; }
        auto astray = [&] (int j) { const float* x = &m.xyz[3 * (size_t) j]; float t = 0, d2 = 0; for (size_t c = 0; c < 3; ++c) t += (x[c] - A[c]) * along[c]; t = std::clamp (t / len2, 0.f, 1.f); for (size_t c = 0; c < 3; ++c) { const float d = x[c] - A[c] - t * along[c]; d2 += d * d; } return d2; };
        queue.push_back (b); hops[(size_t) b] = 0; // searched from the far end, so that it reads off forwards
        for (size_t q = 0; q < queue.size(); ++q) // atoms come up in order of distance, so each one's best way on is settled before it is used
        {
            const int i = queue[q]; const auto here = (size_t) i; if (i == a) break; const float so = cost[here] + astray (i);
            for (int e = m.first[here]; e < m.first[here + 1]; ++e)
            {
                const int j = m.dst[(size_t) e]; const auto to = (size_t) j; const bool fresh = hops[to] < 0; if (fresh) { hops[to] = hops[here] + 1; queue.push_back (j); }
                if (fresh || (hops[to] == hops[here] + 1 && so < cost[to])) { cost[to] = so; next[to] = i; }
            }
        }
        path.push_back (a); while (path.back() != b && next[(size_t) path.back()] >= 0) path.push_back (next[(size_t) path.back()]);
    }
};
inline double driftPosition (float drift, double seconds) { return 0.5 - 0.5 * std::cos (2 * pi * 4 * drift * drift * seconds); } // how far along the path, 0..1
inline double heatFade (double temperature) { return 1 + 2 * temperature; }
inline double fadeRate (const Settings& s, double r2) { return heatFade (s.temperature) * 6.91 / std::max (0.02f, s.decay) * (1 + s.damping * s.damping * (r2 - 1)); } // r2 = (mode / lowest mode)^2

class Voice
{
public:
    void allocate()
    {
        for (auto* v : { &a, &b, &c, &d, &g, &h }) v->assign ((size_t) maxResonators, 0);
        order.assign ((size_t) Molecule::maxAtoms, 0); g2.assign (order.size(), 0); h2.assign (order.size(), 0);
        for (auto* v : { &still, &sway, &away }) v->assign ((size_t) maxResonators, 0); dice.assign ((size_t) maxResonators, 1);
        for (auto* v : { &gNext, &hNext, &driveL, &driveR, &loud }) v->assign ((size_t) maxResonators, 0);
        for (auto* v : { &share_, &drive }) v->reserve (order.size()); way.reserve (order.size()); which.assign ((size_t) maxResonators, 0);
    }
    bool active() const { return mol != nullptr; }
    void stop() { mol = nullptr; last = lastR = 0; held = false; }
    void release() { if (held) { held = false; releasedAt = age / sr; } }
    const Molecule* molecule() const { return mol; }
    bool isHeld() const { return held; }
    int note = -1;

    void start (const Molecule& molecule, const Settings& s, double f0, float velocity, double sampleRate, bool useBank, uint32_t randomSeed = 1)
    {
        mol = &molecule; method = s.method; bank = useBank || method != MassSpring || s.pull > 0 || s.temperature > 0; sr = sampleRate; age = 0; last = lastR = 0; quiet = 0; excitation = s.excitation; held = lasts (excitation); releasedAt = 1e9; period = 1 / f0; seed = randomSeed * 2654435761u | 1u; noiseOld = noiseNew = noiseLow = 0;
        i = mol->atomAt (s.strike); o = mol->atomAt (s.listen); o2 = s.listenRight < 0 ? o : mol->atomAt (s.listenRight);
        s0 = fadeRate (s, 1); hf = s.damping * s.damping; pull = s.pull; drift = s.drift; temperature = s.temperature;
        strikeShares (molecule, i, s.width, share_); strikeModes (molecule, share_, drive); wide = strikeReach (s.width) >= 0.001f;
        character = s.character; slope = 1 / (2 * std::sin (pi * f0 / sr)); before = beforeR = 0;
        // Strike: a raised-cosine force pulse. Harder = shorter.
        pulseSeconds = strikeSeconds (s.hardness, f0);
        // Blow: soft puffs at the note's pitch, which hold it in tune as in a flute, with rushing air on top. Harder is brighter. Both waver together.
        if (excitation == Blow) { pulseSeconds = (0.85 - 0.45 * s.hardness) / f0; gust = 1; gustSlow = 0; gustCoeff = 1 - std::exp (-2 * pi * 5 / sr); }
        noiseCoeff = 1 - std::exp (-2 * pi * std::min (0.45 * sr, 400 * std::pow (45.0, (double) s.hardness)) / sr); // hardness: 400 Hz to 18 kHz
        swell = std::min (2.5, 1 / (1 - std::exp (-s0 * swellSeconds))); // push harder at first, so slow-ringing molecules still speak promptly, but not so hard that the high overtones screech
        listVibrations (f0); breath = 0; if (excitation == Blow) { const double puffs = puffPower (f0, g).first, air = airPower (g); breath = std::sqrt (0.9 * puffs / (air + 1e-30)); airSwell = std::min (2.0, 1 / std::sqrt (1 - std::exp (-2 * s0 * swellSeconds))); } level = velocity * normalise (f0, g); levelR = o2 == o ? level : velocity * normalise (f0, h);
        startMoving();
        if (bank) startResonators(); else startSprings (f0);
    }

    void render (float* out, float* right, int num)
    {
        float peak = 0;
        for (int k = 0; k < num; ++k)
        {
            if (excitation == Noise || excitation == Blow) nextNoise();
            if (moving) move();
            if (temperature > 0 && age % wanderSteps == 0) wander();
            float y = bank ? tickResonators() : tickSprings();
            const float yr = other; last = shape (y, before) * level; lastR = same ? last : shape (yr, beforeR) * levelR;
            out[k] += last; if (right != nullptr) right[k] += lastR; peak = std::max (peak, std::max (std::abs (last), std::abs (lastR))); ++age;
        }
        quiet = peak < 1.0e-5f ? quiet + num : 0;
        if ((! held && quiet > sr * 0.1 && age > sr * 0.1) || ! std::isfinite (peak)) stop();
    }
    float last = 0, lastR = 0;
    long age = 0;
    int stepsPerSample() const { return bank ? 1 : os; }

    // How a note will be made, and roughly what share of a CPU core it takes (measured on Apple silicon). Mass-spring notes too heavy
    // to simulate directly are played by an equivalent bank of resonators instead, so that chords always fit.
    struct Plan { bool bank = true; double share = 0; };
    static constexpr double noteBudget = 0.07; static constexpr int maxResonators = 1700, maxHarmonics = 40;
    static int tubeResonators (double sr) { return std::min (1600, (int) (noteBudget / (sr * 0.5e-9))); }
    static Plan plan (const Molecule& m, const Settings& s, double f0, double sr)
    {
        const int method = s.method; const bool allowBank = s.allowBank;
        const double bank = (method == Waveguide ? tubeResonators (sr) : m.m) * sr * ((s.drift > 0 ? 0.7e-9 : 0.5e-9) + (s.temperature > 0 ? 0.1e-9 : 0)); if (method != MassSpring || s.pull > 0 || s.temperature > 0) return { true, bank }; // springs have the overtones they have, so pulling or warming them needs resonators
        const double direct = m.e * sr * springSteps (m, f0, sr) * 0.7e-9; return allowBank && direct > noteBudget && bank < direct ? Plan { true, bank } : Plan { false, direct };
    }
    double share = 0;

    static int springSteps (const Molecule& m, double f0, double sr)
    {
        const double ratio = m.lamMax / m.lam[0]; int n = 1;
        while (n < 64 && 4 * std::pow (std::sin (std::min (pi / 2, pi * f0 / (sr * n))), 2) * ratio >= 3.2) ++n;
        return n;
    }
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
        const bool air = excitation == Blow; const double fadeOut = t < releasedAt ? 1.0 : 1 - (t - releasedAt) / (air ? 0.05 : 0.02); if (fadeOut <= 0) return 0;
        const double fadeIn = std::min (1.0, t / (air ? 0.05 : 0.01)), early = t < swellSeconds ? 1 : std::max (0.0, 1 - (t - swellSeconds) / 0.01), extra = 1 + (swell - 1) * early, puff = pulse (std::fmod (t, period)) - 0.5 * pulseSeconds / period;
        if (air) return (puff * extra + breath * (1 + (airSwell - 1) * early) * (noiseOld + part * (noiseNew - noiseOld))) * gust * fadeIn * fadeOut;
        return puff * fadeIn * fadeOut * extra; // no steady push, only the changing part
    }
    void nextNoise()
    {
        seed ^= seed << 13; seed ^= seed >> 17; seed ^= seed << 5; const double t = age / sr, even = seed / 2147483648.0 - 1, white = excitation == Blow ? even : t < burstSeconds * 8 ? even * std::exp (-t / burstSeconds) : 0;
        if (excitation == Blow) { gustSlow += gustCoeff * (even - gustSlow); gust = std::clamp (1 + 0.25 * gustSlow / std::sqrt (gustCoeff / 6), 0.4, 1.6); } // wavers a few times a second, by about a quarter
        noiseLow += noiseCoeff * (white - noiseLow); noiseOld = noiseNew; noiseNew = noiseLow;
    }

    // Lists everything that will ring: frequency (c, per sample), fade (d, per second), and strength on each side (g, h).
    void listVibrations (double f0)
    {
        count = 0; const int m = mol->m; const auto mm = (size_t) m; const double w1 = 2 * pi * f0 / sr, top = 0.9 * pi;
        const float *Vi = drive.data(), *Vl = mol->V.data() + (size_t) o * mm, *Vr = mol->V.data() + (size_t) o2 * mm;
        // k: which vibration, or -1 for a harmonic itself. dl, dr: how strongly it is driven, so that gain = drive * its size at the listening atom
        auto add = [&] (double w, double fade, double left, double right, int k, double dl, double dr) { if (count >= maxResonators || w > top) return; const auto q = (size_t) count++; which[q] = k; driveL[q] = (float) dl; driveR[q] = (float) dr; c[q] = (float) w; d[q] = (float) fade; g[q] = (float) left; h[q] = (float) right; };
        if (method != Waveguide)
        {
            const int steps = method == MassSpring ? springSteps (*mol, f0, sr) : 0; const double s1 = steps > 0 ? std::sin (w1 / (2 * steps)) : 0; // stepping through time bends mass-spring's high overtones slightly
            for (int k = 0; k < m; ++k)
            {
                const double r2 = mol->lam[(size_t) k] / mol->lam[0], r = std::sqrt (r2), w = w1 * pulled (steps > 0 ? 2 * steps * std::asin (std::min (1.0, s1 * r)) / w1 : r, pull); if (w > top) break;
                add (w, s0 * (1 + hf * (r2 - 1)) * looseness (k), Vi[k] * Vl[k], Vi[k] * Vr[k], k, Vi[k], Vi[k]);
            }
            return;
        }
        // Tubes: every bond is one cycle of the note long. A wave crossing tube after tube comes back in step with itself at each harmonic of
        // the note, and just above and below it for each vibration of the molecule. Losses at the joints make the wider ones fade sooner.
        const int harmonics = std::max (1, std::min (maxHarmonics, (int) (top / w1))), most = std::min (m, (tubeResonators (sr) / harmonics - 1) / 2);
        auto joint = [this] (int k) { return 12.0 * (1 - std::cos (mol->theta (k))); };
        for (int k = 0; k < m; ++k) { order[(size_t) k] = k; b[(size_t) k] = (float) (std::abs (Vi[k]) * (std::abs (Vl[k]) + std::abs (Vr[k])) / (1 + joint (k))); }
        std::partial_sort (order.begin(), order.begin() + most, order.begin() + m, [this] (int x, int y) { return b[(size_t) x] > b[(size_t) y]; });
        double sum[2] {}, big[2] {}, crowd[2] {}; for (int q = 0; q < most; ++q) { const auto k = order[(size_t) q]; for (int side = 0; side < 2; ++side) { const double v = Vi[k] * (side ? Vr : Vl)[k]; sum[side] += 2 * v * v; big[side] = std::max (big[side], std::abs (v)); if (mol->theta (k) < 0.19) crowd[side] += std::abs (v); } } // crowd: those within about half a semitone of the note, which blur into it and could drag it out of tune
        double middle[2]; for (int side = 0; side < 2; ++side) middle[side] = std::max ({ 1.0 / mol->massTotal, 2.0 * big[side], 0.7 * std::sqrt (sum[side]), 1.5 * crowd[side] }); // the whole molecule moving as one: the harmonic itself, kept strong enough to carry the pitch
        // A real wave would take a cycle per bond to reach the listener, far too late on low notes. So the signs are chosen to have the vibrations
        // already spread out when the note starts: their sizes are the molecule's own, and together they begin at a moderate level.
        for (int side = 0; side < 2; ++side) { double soFar = 0; auto& to = side ? h2 : g2; for (int q = 0; q < most; ++q) { const auto k = (size_t) order[(size_t) q]; const double v = std::abs (Vi[k] * (side ? Vr : Vl)[k]), sign = 2 * soFar > 0.5 * std::sqrt (sum[side]) ? -1 : 1; soFar += sign * v; to[(size_t) q] = (float) (sign * v); } }
        for (int j = 1; j <= harmonics; ++j)
        {
            const double flip = std::cos (pi * j * j / harmonics) < 0 ? -1 : 1; // stops all the harmonics peaking at the same moment
            add (j * w1, s0 * (1 + hf * (j * j - 1)), flip * middle[0], flip * middle[1], -1, flip * middle[0], flip * middle[1]);
            for (int q = 0; q < most; ++q) for (double side : { -1.0, 1.0 })
            {
                const int k = order[(size_t) q]; const double r = j + side * (1 - pull) * mol->theta (k) / (2 * pi), push = flip * std::abs (Vi[k]); add (r * w1, s0 * (1 + hf * std::max (0.0, r * r - 1) + joint (k)), flip * g2[(size_t) q], flip * h2[(size_t) q], k, g2[(size_t) q] < 0 ? -push : push, h2[(size_t) q] < 0 ? -push : push);
            }
        }
    }
    // How strongly a bow's slips or a breath's puffs come through, and the least it should count as.
    std::pair<double, double> puffPower (double f0, const std::vector<float>& size) const
    {
        const double w1 = 2 * pi * f0 / sr, top = 0.9 * pi; double sum = 0, floor = 0;
        std::array<double, 25> re {}, im {}, at {}, loss {}; int harmonics = 0; for (int j = 1; j <= 24 && j * w1 < top; ++j) { harmonics = j; at[(size_t) j] = 4 * std::pow (std::sin (j * w1 / 2), 2); loss[(size_t) j] = 2 * std::sin (j * w1) / sr; }
        for (size_t q = 0; q < (size_t) count; ++q)
        {
            const double own = 4 * std::pow (std::sin (c[q] / 2), 2); for (size_t j = 1; j <= (size_t) harmonics; ++j) { const double x = own - at[j], y = loss[j] * d[q], z = x * x + y * y + 1e-30; re[j] += size[q] * x / z; im[j] -= size[q] * y / z; }
        }
        for (int j = 1; j <= harmonics; ++j) { const auto q = (size_t) j; const double F = pulseSeconds * f0 * strikeSpectrum (j * f0 * pulseSeconds); sum += F * F * (re[q] * re[q] + im[q] * im[q]) * std::pow (shapeGain (j * w1), 2); if (j == 1) floor = std::pow (F / (loss[1] * s0 + 1e-30) / mol->massTotal, 2); }
        return { sum, floor };
    }
    double airSize (size_t q) const { const double c1 = 1 - noiseCoeff; return noiseCoeff * std::sqrt (sr / 6 / d[q] / (1 + c1 * c1 - 2 * c1 * std::cos (c[q]))) * shapeGain (c[q]) / std::sin (c[q]); } // a steady rush of air through one vibration
    double airPower (const std::vector<float>& size) const
    {
        double sum = 0; for (size_t q = 0; q < (size_t) count; ++q) { double strength = size[q]; const size_t first = q; while (method != Waveguide && q + 1 < (size_t) count && c[q + 1] - c[q] < 1e-4f * c[q]) strength += size[++q]; sum += std::pow (strength * airSize (first), 2); } return sum;
    }
    // Estimated loudness, so every molecule / method / note comes out at a similar level.
    float normalise (double f0, const std::vector<float>& size) const
    {
        double sum = 0, floor = 0;
        if (lasts (excitation)) { const auto p = puffPower (f0, size); sum = p.first; floor = p.second; if (excitation == Blow) sum = 3 * (sum + breath * breath * airPower (size)); /* air peaks well above its average, so this keeps it level with the bow */ }
        else for (size_t q = 0; q < (size_t) count; ++q)
        {
            double strength = size[q]; while (method != Waveguide && q + 1 < (size_t) count && c[q + 1] - c[q] < 1e-4f * c[q]) strength += size[++q]; // symmetrical molecules have vibrations at the same pitch, which add up or cancel
            // Noise: the typical size of a random burst at this frequency, after its lowpass, less what fades during the burst
            const double w = c[q], c1 = 1 - noiseCoeff, G = excitation == Noise ? std::sqrt (sr / 6 / (1 / burstSeconds + d[q]) * noiseCoeff * noiseCoeff / (1 + c1 * c1 - 2 * c1 * std::cos (w))) : pulseSeconds * sr * 0.5 * strikeSpectrum (w * sr / (2 * pi) * pulseSeconds);
            const double one = G * shapeGain (w) / std::sin (w); sum += std::pow (strength * one, 2.0); floor += std::pow (one / mol->massTotal, 2.0);
        }
        return (float) (0.2 / std::sqrt (std::max (sum, 0.05 * floor) + 1e-30)); // floor: don't boost near-silent positions
    }

    //== Drift == The two listening points swap places and back, walking along the bonds. Between two atoms the sound is a blend of both.
    // In mono, or with both at one atom, they walk to the struck atom and back instead.
    void startMoving()
    {
        moving = false; same = o2 == o; if (drift <= 0) return;
        way.find (*mol, o, same ? i : o2); if (way.path.size() < 2) return;
        moving = true; segment = -1; const double w1 = 2 * pi / (period * sr);
        for (size_t q = 0; q < (size_t) count; ++q) // roughly how loud each vibration comes out, to keep the level even along the way
        {
            const double w = c[q]; double x;
            if (lasts (excitation)) { const double j = std::max (1.0, std::round (w / w1)); const auto z = bowed (w, std::min (3.0, j * w1), d[q] / sr); x = pulseSeconds / period * strikeSpectrum (j * pulseSeconds / period) * std::hypot (z[0], z[1]); if (excitation == Blow) x = std::hypot (x, breath * airSize (q) / shapeGain (w)); }
            else { const double c1 = 1 - noiseCoeff; x = (excitation == Noise ? 1 / std::sqrt ((1 / burstSeconds + d[q]) * (1 + c1 * c1 - 2 * c1 * std::cos (w))) : strikeSpectrum (w * sr / (2 * pi) * pulseSeconds)) / std::sin (w); }
            loud[q] = (float) std::pow (x * shapeGain (w), 2);
        }
        startL = loudness (o, driveL); startR = loudness (o2, driveR); move();
    }
    float sizeAt (const float* v, size_t q) const { return which[q] < 0 ? 1.f : method == Waveguide ? std::abs (v[which[q]]) : v[which[q]]; }
    float loudness (int atom, const std::vector<float>& driven) const
    {
        const float* v = mol->V.data() + (size_t) atom * (size_t) mol->m; float sum = 0; for (size_t q = 0; q < (size_t) count; ++q) { const float x = driven[q] * sizeAt (v, q); sum += x * x * loud[q]; } return std::sqrt (sum) + 1e-30f;
    }
    // Gains for listening at one atom. Quiet atoms are turned up, but only to twice as loud. Returns that correction.
    float listenAt (int atom, const std::vector<float>& driven, float from, std::vector<float>& to) const
    {
        const float* v = mol->V.data() + (size_t) atom * (size_t) mol->m; const float fix = std::min (2.f, from / loudness (atom, driven));
        for (size_t q = 0; q < (size_t) count; ++q) to[q] = fix * driven[q] * sizeAt (v, q); return fix;
    }
    void move()
    {
        const auto& path = way.path;
        const int steps = (int) path.size() - 1; const double x = steps * driftPosition (drift, age / sr); const int now = std::min (steps - 1, (int) x); blend = (float) (x - now);
        if (now == segment) return; segment = now; const auto from = (size_t) now, back = (size_t) (steps - now);
        l1 = path[from]; l2 = path[from + 1]; even[0] = listenAt (l1, driveL, startL, g); even[1] = listenAt (l2, driveL, startL, gNext);
        if (! same) { r1 = path[back]; r2 = path[back - 1]; even[2] = listenAt (r1, driveR, startR, h); even[3] = listenAt (r2, driveR, startR, hNext); }
    }

    //== Temperature == Every vibration's pitch takes its own slow random walk, about its proper place. Those at the note itself hardly stray, to hold the pitch.
    static constexpr int wanderSteps = 64;
    void startWandering()
    {
        const double w1 = 2 * pi / (period * sr); uint32_t x = seed; for (size_t q = 0; q < (size_t) count; ++q)
        {
            const double w = c[q], cents = temperature * (w < 1.06 * w1 ? 4 : 35); still[q] = (float) (2 * std::exp (-d[q] / sr) * std::cos (w)); sway[q] = (float) (2 * std::exp (-d[q] / sr) * std::sin (w) * w * (std::pow (2, cents / 1200) - 1)); away[q] = 0;
            if (method == Waveguide || q == 0 || c[q] - c[q - 1] >= 1e-4f * c[q - 1]) x = x * 1664525u + 1013904223u; // those at the same pitch wander together, as symmetrical molecules have many that cancel out
            dice[q] = x | 1u;
        }
    }
    void wander()
    {
        const float back = (float) (2 * pi * 0.7 * wanderSteps / sr), step = std::sqrt (6 * back); // settles to a spread of about 1
        float* __restrict to = c.data(); float* __restrict a_ = away.data(); uint32_t* __restrict r = dice.data(); const float *s = still.data(), *y = sway.data();
        for (int q = 0; q < count; ++q) { r[q] = r[q] * 1664525u + 1013904223u; const float random = (float) (int32_t) r[q] * (1 / 2147483648.f); a_[q] = std::clamp (a_[q] * (1 - back) + step * random, -2.5f, 2.5f); to[q] = s[q] - y[q] * a_[q]; }
    }

    //== Resonators ==
    void startResonators()
    {
        if (temperature > 0) startWandering();
        for (size_t q = 0; q < (size_t) count; ++q) { const double w = c[q], rad = std::exp (-d[q] / sr); c[q] = (float) (2 * rad * std::cos (w)); d[q] = (float) (-rad * rad); a[q] = b[q] = 0; }
    }
    float tickResonators()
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
            if (! same) for (int k = 0; k < count; ++k) s2 += x[k] * H[k];
            if (moving)
            {
                float t = 0, t2 = 0; const float *Gn = gNext.data(), *Hn = hNext.data(); for (int k = 0; k < count; ++k) t += x[k] * Gn[k];
                if (! same) for (int k = 0; k < count; ++k) t2 += x[k] * Hn[k];
                s += blend * (t - s); s2 += blend * (t2 - s2);
            }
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
            if (! wide) v[i] += F / M[i]; else if (F != 0) for (int j = 0; j < n; ++j) v[j] += F * share_[(size_t) j] / M[j];
            for (int j = 0; j < n; ++j) u[j] += v[j];
            std::swap (c, d);
        }
        if (! moving) { other = a[(size_t) o2]; return a[(size_t) o]; }
        auto at = [this] (int p, int q, float ep, float eq) { const float x = ep * a[(size_t) p], y = eq * a[(size_t) q]; return x + blend * (y - x); };
        other = same ? 0 : at (r1, r2, even[2], even[3]); return at (l1, l2, even[0], even[1]);
    }

    const Molecule* mol = nullptr;
    std::vector<float> a, b, c, d, g, h, g2, h2; std::vector<int> order;
    double sr = 48000, s0 = 1, hf = 0, pulseSeconds = 0.001;
    float level = 0, kL = 0, kLp = 0, kD = 0, other = 0, levelR = 0, character = 0, before = 0, beforeR = 0;
    double slope = 1, period = 1, releasedAt = 0, swell = 1, noiseOld = 0, noiseNew = 0, noiseLow = 0, noiseCoeff = 1, breath = 0, airSwell = 1, gust = 1, gustSlow = 0, gustCoeff = 0;
    uint32_t seed = 1; bool held = false; int excitation = Hit, o2 = 0;
    int method = 0, i = 0, o = 0, count = 0, os = 1; bool bank = true;
    long sub = 0, quiet = 0;
    std::vector<float> share_, drive, driveL, driveR, gNext, hNext, loud; std::vector<int> which; PathFinder way; // share_: each atom's part of the push
    std::vector<float> still, sway, away; std::vector<uint32_t> dice; float temperature = 0; // for the wandering
    double pull = 0; float drift = 0, blend = 0, startL = 1, startR = 1, even[4] {}; int segment = -1, l1 = 0, l2 = 0, r1 = 0, r2 = 0; bool wide = false, moving = false, same = true;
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
        double f0 = 440.0 * std::pow (2.0, (note - 69) / 12.0 + s.octaves), share = 0; auto plan = Voice::plan (m, s, f0, sr);
        while (plan.share > cpuBudget && f0 > 30) { f0 *= 0.5; plan = Voice::plan (m, s, f0, sr); } // only possible when the bank is not allowed
        share = plan.share;
        for (;;)
        {
            Voice* free = nullptr; Voice* oldest = nullptr; double used = share;
            for (auto& x : voices) { if (! x.active()) free = &x; else { used += x.share; if (! oldest || x.age > oldest->age) oldest = &x; } }
            if (free != nullptr && (used <= cpuBudget || oldest == nullptr)) { free->start (m, s, f0, velocity, sr, plan.bank, ++notes); free->share = share; free->note = note; return f0; }
            declick += oldest->last; declickR += oldest->lastR; end (*oldest); oldest->stop(); // fade out what the stolen voice was doing
        }
    }
    // Only bowed and blown notes last as long as the key (or pedal) is down; the others are left to ring.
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
    std::array<int, 32> ended {}; int numEnded = 0; // bowed and blown notes that have just finished, for the picture; whoever reads them sets numEnded to 0
    std::array<Voice, numVoices> voices;
private:
    void end (Voice& v) { if (v.isHeld() && numEnded < (int) ended.size()) ended[(size_t) numEnded++] = v.note % waiting; v.release(); }
    static constexpr int waiting = 1000; // added to a note's number while the pedal holds it
    double sr = 48000; float declick = 0, declickR = 0; uint32_t notes = 0; bool pedal = false;
};
}
