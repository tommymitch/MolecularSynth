// Chooses starting settings that suit a molecule, from its structure alone, so loaded files get a voice too (no JUCE).
// Which way each setting moves follows from the structure; how far is a matter of taste.
#pragma once
#include "Engine.h"

namespace mol
{
struct Voicing { float strike = .12f, listen = 1, listenRight = .45f, hardness = .5f, decay = 1.5f, damping = .2f; int octaves = 0; };

inline int sizeOctaves (const Molecule& m) { return std::clamp ((int) std::lround (-std::log2 (m.massTotal / 90) / 2), -2, 2); } // for the size tuning switch: big is low
inline Voicing voicing (const Molecule& m)
{
    Voicing v; const int modes = std::min (40, m.m); double loose = 0, hydrogen = 0, strong = 0; const int low = std::min (10, m.m);
    for (int k = 0; k < low; ++k) loose += m.weakShare[(size_t) k] / low;               // how much the slow vibrations lean on weak links
    for (int e : m.element) hydrogen += e == 1; hydrogen /= m.n;
    for (char w : m.weak) strong += w ? 0 : 0.5;
    if (strong < 0.75 * (m.n - 1)) { strong = m.e / 2; loose = 0; hydrogen = 0; } // ice, say: the weak links are not extras but what holds it together
    const double rigid = std::max (0.0, (strong - m.n + 1) / m.n); // closed loops of strong bonds, per atom
    double across[3] {}; for (int j = 0; j < m.n; ++j) for (size_t c = 0; c < 3; ++c) across[c] += std::pow (m.xyz[(size_t) j * 3 + c], 2) / m.n; // the loader lines the longest side up with x
    const double slender = std::max (0.0, 1 - std::sqrt ((across[1] + across[2]) / (across[0] + 1e-12))); // 1: a line, 0: as wide as it is long
    v.decay = (float) std::clamp (1.4 * std::pow (2, 4.4 * rigid - 5 * loose - 1.6 * hydrogen + 2.2 * slender), 0.12, 9.0); // stiff cages and long ropes ring on, floppy folds do not
    v.damping = (float) std::clamp (0.24 * std::pow (2, -5 * rigid - 1.5 * slender) + 0.6 * loose * (1 - slender) + 0.08 * hydrogen, 0.02, 0.7);
    v.hardness = (float) std::clamp (0.5 + 0.7 * rigid - 0.55 * loose + 0.15 * slender + (m.n < 100 ? 0.15 : 0.0), 0.1, 1.0);
    v.octaves = sizeOctaves (m);

    // Strike and listening points that bring out many vibrations rather than mostly the lowest, while keeping enough of that for the pitch.
    std::vector<double> gain; const double len = strikeSeconds (v.hardness, 262); for (int k = 0; k < modes; ++k) gain.push_back (strikeSpectrum (262 * std::sqrt (m.lam[(size_t) k] / m.lam[0]) * len));
    std::vector<double> p ((size_t) modes), left; auto spread = [&] (int i, int o) // variety, 0 to about 3.7, or negative if the pitch would be lost
    {
        double sum = 1e-30, h = 0; for (int k = 0; k < modes; ++k) { const double a = m.V[(size_t) (i * m.m + k)] * m.V[(size_t) (o * m.m + k)] * gain[(size_t) k]; p[(size_t) k] = a * a; sum += a * a; }
        for (auto& x : p) { x /= sum; if (x > 1e-9) h -= x * std::log (x); } return p[0] < 0.15 ? p[0] - 1 : h;
    };
    const int step = 1 + m.n / 200; double best = -9; int si = 0, li = 0, ri = 0;
    for (int i = 0; i < m.n; i += step) for (int o = 0; o < m.n; o += step) if (i != o) if (const double h = spread (i, o); h > best) { best = h; si = i; li = o; }
    spread (si, li); left = p; best = -9;
    for (int o = 0; o < m.n; ++o) if (o != li && o != si) { const double h = spread (si, o); double apart = 0; for (int k = 0; k < modes; ++k) apart += std::abs (p[(size_t) k] - left[(size_t) k]) / 2; if (h + 2 * apart > best) { best = h + 2 * apart; ri = o; } }
    auto at = [&m] (int j) { return (float) j / (float) (m.n - 1); }; v.strike = at (si); v.listen = at (li); v.listenRight = at (ri); return v;
}
}
