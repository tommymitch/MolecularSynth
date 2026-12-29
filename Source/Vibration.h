// Slow-motion picture of a wave travelling through a molecule (no JUCE). The strike raises a small bump at the struck atom, which spreads
// from atom to atom along the bonds, reflects at the ends and settles into the slow vibrations. It uses the molecule's own vibrations and the
// settings of the sound, but it is made to be seen: slowed right down, and quick-fading sounds are shown for long enough to cross the molecule.
#pragma once
#include "Engine.h"

namespace mol
{
struct Strike { uint64_t molecule = 0; /* Molecule::id */ int atom = 0; double f0 = 261.6, seconds = 0; float velocity = 1; Settings settings; int note = 0; bool ends = false; /* true: a bowed or blown note has finished */ };

class Vibration
{
public:
    static constexpr double lowestHz = 0.8; // a wave takes about half a cycle of this, 0.6 s, to go from end to end
    static double fadeSeconds (double decay) { return 6 * std::pow (std::max (0.02, decay), 0.6); } // to fade by 60 dB. Follows the sound's decay, stretched for short ones, or they would be gone before the wave got anywhere
    void clear() { notes.clear(); }
    void add (const Molecule& m, const Strike& s)
    {
        if (s.ends) { for (auto& x : notes) if (x.note == s.note && x.end > s.seconds) x.end = s.seconds; return; }
        if (notes.size() >= (size_t) Synth::numVoices) notes.erase (notes.begin());
        Note x; x.start = s.seconds; x.note = s.note; x.bow = lasts (s.settings.excitation); x.end = x.bow ? 1e18 : s.seconds; strikeShares (m, s.atom, s.settings.width, share); strikeModes (m, share, drive);
        // How sharp the bump is: the harder the strike, the narrower. Vibrations much faster than this take no part.
        if (x.bow) x.ripple = finest (m, s.atom, s.settings.excitation == Blow ? ripple / 2 : ripple); // a breath makes broader ripples than a bow
        const double sharp = x.bow ? sharpness * x.ripple : s.settings.excitation == Noise ? 11 : 5 + 6 * s.settings.hardness, fade = 6.91 / fadeSeconds (s.settings.decay / heatFade (s.settings.temperature)); double sum = 0;
        // First the molecule moving as one, which has no pitch and so no part in the sound. Without it, atoms the wave has yet to reach would not be still.
        x.amp.push_back (1 / m.massTotal); x.speed.push_back (1e-4); x.fade.push_back (fade); sum = 1 / m.massTotal * (double) m.n / m.massTotal;
        for (size_t k = 0; k < (size_t) m.m; ++k)
        {
            const double r = pulled (std::sqrt (m.lam[k] / m.lam[0]), s.settings.pull), part = r / sharp; if (part > 3) break;
            const double amp = drive[k] * std::exp (-0.5 * part * part); x.amp.push_back (amp); x.speed.push_back (2 * pi * lowestHz * r); x.fade.push_back (fade * (1 + part * part)); sum += amp * amp;
        }
        const double typical = std::sqrt (sum / m.n); // so that every molecule lights up by a similar amount
        for (auto& a : x.amp) a *= s.velocity / (1.5 * typical + 1e-12);
        if (x.bow) // the bow rocks the atom to and fro, sending out ripple after ripple
        {
            const double w = x.ripple * 2 * pi * lowestHz, fading = fade * 0.55; double total = 0, usual = 0; x.release = fade; // fading: how fast ripples weaken on their way, so a longer decay carries them further
            for (size_t k = 0; k < x.amp.size(); ++k)
            {
                const double own = x.speed[k], p = own * own + fading * fading - w * w, q = 2 * fading * w, d = p * p + q * q; x.inStep.push_back (p / d); x.late.push_back (-q / d); x.settle.push_back (fading + 2 * std::max (0.0, 1 - 2 * own / w)); // the slowest vibrations settle sooner, so that the start of the bow leaves no lasting lean
                x.fade[k] = fading; total += x.amp[k] * x.amp[k] / d;
            }
            std::vector<double> re0, im0; for (size_t k = 0; k < x.amp.size(); ++k) { const double p = x.speed[k] * x.speed[k] + loss * loss - w * w, q = 2 * loss * w, d = p * p + q * q; re0.push_back (x.amp[k] * p / d); im0.push_back (-x.amp[k] * q / d); usual += x.amp[k] * x.amp[k] / d; }
            const double level = std::sqrt (total / m.n), usualLevel = std::sqrt (usual / m.n); for (auto& a : x.amp) a *= 0.5 * s.velocity / (level + 1e-30);
            // Ripples thin out on their way, so each atom's movement is evened out: the pattern and the timing are the molecule's, the strength mostly is not.
            // Always worked out for a middling decay, so that short decays still die away sooner and long ones go further.
            const size_t mm = (size_t) m.m, used = x.amp.size(); x.even.resize ((size_t) m.n);
            for (size_t j = 0; j < (size_t) m.n; ++j)
            {
                const float* v = m.V.data() + j * mm; double re = re0[0], im = im0[0]; for (size_t k = 1; k < used; ++k) { re += v[k - 1] * re0[k]; im += v[k - 1] * im0[k]; }
                x.even[j] = (float) std::min (6.0, std::pow (usualLevel / (std::hypot (re, im) + 1e-30), 0.7));
            }
        }
        notes.push_back (std::move (x));
    }
    // Fills u with each atom's displacement (around -1..1, more at the struck atom to begin with). Returns false once everything has died away.
    bool update (const Molecule& m, double seconds, std::vector<float>& u)
    {
        u.assign ((size_t) m.n, 0.f); mix.assign ((size_t) m.m + 1, 0.f); size_t used = 0;
        auto spread = [&] (size_t upTo, const std::vector<float>* even) // from vibrations to atoms
        {
            for (size_t j = 0; j < (size_t) m.n; ++j) { const float* v = m.V.data() + j * (size_t) m.m; float s = mix[0]; for (size_t k = 1; k < upTo; ++k) s += v[k - 1] * mix[k]; u[j] += even != nullptr ? s * (*even)[j] : s; }
            std::fill (mix.begin(), mix.end(), 0.f);
        };
        for (auto& x : notes) if (x.bow) { bowedNote (x, seconds); spread (x.amp.size(), &x.even); }
        for (auto it = notes.begin(); it != notes.end();)
        {
            const double t = std::max (0.0, seconds - it->start), fading = std::max (0.0, seconds - it->end), rise = std::min (1.0, t / 0.04); double left = 0;
            if (it->bow) left = std::exp (-it->release * fading);
            else for (size_t k = 0; k < it->amp.size(); ++k)
            {
                const double a = it->amp[k] * std::exp (-it->fade[k] * t) * rise; left = std::max (left, std::abs (a)); mix[k] += (float) (a * std::cos (it->speed[k] * t));
            }
            if (! it->bow) used = std::max (used, it->amp.size());
            if (left * 0.2 < 0.01 && fading > 0.1) it = notes.erase (it); else ++it;
        }
        spread (used, nullptr);
        return ! notes.empty();
    }
private:
    static constexpr double ripple = 10;       // how much faster the bow rocks than the slowest vibration, at most: about five ripples along the molecule, eight a second
    static constexpr double sharpness = 1.2;   // finest detail in the bow's push, compared with its ripples
    static constexpr double loss = 0.5;        // per second, at a middling decay of about 1.5 s: ripples keep most of their strength all the way across, but not for ever, or they would pile up into a standing wave
    // Uneven molecules trap fine ripples near where they start, so this looks for the finest of which enough still gets to the far end. Uses drive.
    double finest (const Molecule& m, int atom, double upTo)
    {
        const auto n = (size_t) m.n, mm = (size_t) m.m; std::vector<char> seen (n, 0); std::vector<int> order { atom }; seen[(size_t) atom] = 1; // nearest first, along the bonds
        for (size_t q = 0; q < order.size(); ++q) for (int e = m.first[(size_t) order[q]]; e < m.first[(size_t) order[q] + 1]; ++e) if (const int j = m.dst[(size_t) e]; ! seen[(size_t) j]) { seen[(size_t) j] = 1; order.push_back (j); }
        const size_t some = std::max<size_t> (1, n * 15 / 100), step = 1 + some / 40; std::vector<float> re (mm), im (mm); double best = 3, most = -1;
        for (double r = std::min (upTo, 0.6 * std::sqrt (m.lamMax / m.lam[0])); r >= 4; r -= 0.5)
        {
            const double unit = 2 * pi * lowestHz, w = r * unit; size_t used = 0; for (; used < mm; ++used)
            {
                const double own = std::sqrt (m.lam[used] / m.lam[0]), part = own / (sharpness * r); if (part > 3) break;
                const double p = own * own * unit * unit + loss * loss - w * w, q = 2 * loss * w, a = drive[used] * std::exp (-0.5 * part * part) / (p * p + q * q); re[used] = (float) (a * p); im[used] = (float) (-a * q);
            }
            const double still = 1 / (m.massTotal * (loss * loss - w * w)); auto size = [&] (int j) { const float* v = m.V.data() + (size_t) j * mm; float x = (float) still, y = 0; for (size_t k = 0; k < used; ++k) { x += v[k] * re[k]; y += v[k] * im[k]; } return (double) (x * x + y * y); };
            double nearBy = 1e-30, farOff = 0; for (size_t q = 0; q < some; q += step) { nearBy += size (order[q]); farOff += size (order[n - 1 - q]); }
            const double carried = farOff / nearBy; if (carried > most) { most = carried; best = r; } if (carried > 0.3 * 0.3) return r;
        }
        return best;
    }
    struct Note { double start = 0, end = 0, ripple = 1, release = 1; int note = 0; bool bow = false; std::vector<double> amp, speed, fade, inStep, late, settle; std::vector<float> even; };
    void bowedNote (const Note& x, double seconds)
    {
        const double t = std::max (0.0, seconds - x.start), w = x.ripple * 2 * pi * lowestHz, sn = std::sin (w * t), cs = std::cos (w * t), quiet = std::exp (-x.release * std::max (0.0, seconds - x.end));
        for (size_t k = 0; k < x.amp.size(); ++k) // a push that starts at the top of its swing, so that it does not shove everything to one side: its steady answer, less what would have been there before
        {
            const double A = x.inStep[k], B = x.late[k], s = x.fade[k], own = x.speed[k], free = std::exp (-x.settle[k] * t) * (A * std::cos (own * t) + (s * A - B * w) / own * std::sin (own * t)); mix[k] = (float) (x.amp[k] * quiet * (A * cs - B * sn - free));
        }
    }
    std::vector<Note> notes; std::vector<float> mix, share, drive; // mix[0]: the molecule moving as one, then each vibration
};
}
