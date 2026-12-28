// Slow-motion picture of a ringing molecule (no JUCE). Uses the same modes, strike and damping as the sound,
// but the lowest mode is shown at a speed the eye can follow. Fading happens in real time, alongside the sound.
#pragma once
#include "Engine.h"

namespace mol
{
struct Strike { uint64_t molecule = 0; /* Molecule::id */ int atom = 0; double f0 = 261.6, seconds = 0; float velocity = 1; Settings settings; };

class Vibration
{
public:
    static constexpr double lowestHz = 0.7, highestHz = 12.0; // faster modes would only flicker, so they are left out
    void clear() { notes.clear(); }
    void add (const Molecule& m, const Strike& s)
    {
        if (notes.size() >= (size_t) Synth::numVoices) notes.erase (notes.begin());
        Note x; x.start = s.seconds; const double len = strikeSeconds (s.settings.hardness, s.f0); double sum = 0;
        for (size_t k = 0; k < (size_t) m.m; ++k)
        {
            const double r2 = m.lam[k] / m.lam[0], r = std::sqrt (r2); if (r * lowestHz > highestHz) break;
            const double amp = m.V[(size_t) s.atom * (size_t) m.m + k] * strikeSpectrum (s.f0 * r * len) / r;
            x.amp.push_back (amp); x.speed.push_back (2 * pi * lowestHz * r); x.fade.push_back (fadeRate (s.settings, r2)); sum += amp * amp;
        }
        const double typical = std::sqrt (sum / m.n); // so that every molecule lights up by a similar amount
        for (auto& a : x.amp) a *= s.velocity / (1.5 * typical + 1e-12);
        notes.push_back (std::move (x));
    }
    // Fills u with each atom's displacement (around -1..1). Returns false once everything has died away.
    bool update (const Molecule& m, double seconds, std::vector<float>& u)
    {
        u.assign ((size_t) m.n, 0.f); mix.assign ((size_t) m.m, 0.f); size_t used = 0;
        for (auto it = notes.begin(); it != notes.end();)
        {
            const double t = std::max (0.0, seconds - it->start); double left = 0;
            for (size_t k = 0; k < it->amp.size(); ++k)
            {
                const double a = it->amp[k] * std::exp (-it->fade[k] * t); left = std::max (left, std::abs (a));
                mix[k] += (float) (a * std::sin (it->speed[k] * t));
            }
            used = std::max (used, it->amp.size());
            if (left * 0.2 < 0.01) it = notes.erase (it); else ++it;
        }
        for (size_t j = 0; j < (size_t) m.n; ++j)
        {
            const float* v = m.V.data() + j * (size_t) m.m; float s = 0;
            for (size_t k = 0; k < used; ++k) s += v[k] * mix[k];
            u[j] = s;
        }
        return ! notes.empty();
    }
private:
    struct Note { double start = 0; std::vector<double> amp, speed, fade; };
    std::vector<Note> notes; std::vector<float> mix;
};
}
