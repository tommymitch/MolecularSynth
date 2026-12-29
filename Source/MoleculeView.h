// Rotatable 3D molecule drawn with ordinary JUCE 2D graphics. Drag turns it, scroll or pinch zooms,
// click sets the strike atom, right-click sets the listening atom. Atoms glow as they vibrate.
#pragma once
#include <juce_audio_utils/juce_audio_utils.h>
#include "Look.h"
#include "PdbLoader.h"
#include "Vibration.h"
#include <tuple>

// Passes strikes from the audio thread to the window without locking.
class StrikeQueue
{
public:
    void push (const mol::Strike& s) { const auto w = fifo.write (1); if (w.blockSize1 > 0) items[(size_t) w.startIndex1] = s; }
    bool pop (mol::Strike& s) { const auto r = fifo.read (1); if (r.blockSize1 == 0) return false; s = items[(size_t) r.startIndex1]; return true; }
private:
    juce::AbstractFifo fifo { 64 }; std::array<mol::Strike, 64> items;
};

class MoleculeView : public juce::Component, private juce::Timer
{
public:
    static inline const juce::Colour ink = look::ink, strikeColour = look::excite, listenColour = look::listen, bondColour { 0xff7d8a98 }, atomColour { 0xffc4ccd4 }, plusColour { 0xffff3d9a }, minusColour { 0xff35e08a }, heavyColour { 0xffa45cff };
    static inline const std::vector<juce::Colour> elementColours { atomColour, juce::Colour (0xffffffff), juce::Colour (0xff5b7cff), // C H N O S P
                                                                    juce::Colour (0xffff5544), juce::Colour (0xffffd93b), juce::Colour (0xffff8c1a), juce::Colour (0xffb98cff), juce::Colour (0xffb8e986) }; // violet: anything else; pale green: chlorine

    // Finds a molecule by menu position and real atoms on / off. May return nullptr: nothing loaded yet.
    using Finder = std::function<const mol::Molecule* (int, bool)>;
    // Hold the lock while using a molecule, as loading a file replaces it.
    MoleculeView (juce::AudioProcessorValueTreeState& s, StrikeQueue& q, Finder f, juce::CriticalSection& l) : state (s), queue (q), finder (f), lock (l)
    {
        setComponentID ("moleculeView"); setOpaque (true); addAndMakeVisible (reset); addAndMakeVisible (move);
        reset.onClick = [this] { turn = start(); zoom = 1; repaint(); };
        move.setToggleState (state.state.getProperty ("moveAtoms", false), juce::dontSendNotification); move.setTooltip ("Shift the atoms as well as lighting them up. The directions are illustrative.");
        move.onClick = [this] { state.state.setProperty ("moveAtoms", move.getToggleState(), nullptr); repaint(); };
        startTimerHz (60);
    }
    void resized() override { auto r = getLocalBounds().reduced (16, 8).removeFromBottom (24); reset.setBounds (r.removeFromRight (84)); r.removeFromRight (8); move.setBounds (r.removeFromRight (112)); }

    void paint (juce::Graphics& g) override
    {
        const juce::ScopedLock sl (lock); g.fillAll (ink); g.setFont (look::font (15)); g.setColour (look::dim);
        if (! ready()) { g.drawText ("Drop a PDB file here, or press Load file", getLocalBounds(), juce::Justification::centred); return; }
        const auto& m = current(); auto weight = [&m] (size_t j) { return m.heavy.empty() ? 0.f : m.heavy[j]; }; // 1: swapped for a heavier isotope, and drawn violet
        ringing = vibration.update (m, now(), u); project(); findStruck (m);
        order.clear();
        for (int j = 0; j < m.n; ++j) order.push_back ({ pts[(size_t) j].depth + 0.01f, j });
        for (int q = 0; q < m.e; ++q) if (m.src[(size_t) q] < m.dst[(size_t) q])
            order.push_back ({ 0.5f * (pts[(size_t) m.src[(size_t) q]].depth + pts[(size_t) m.dst[(size_t) q]].depth), -1 - q });
        std::sort (order.begin(), order.end(), [] (auto& a, auto& b) { return a.first < b.first; }); // back to front
                for (auto& [depth, id] : order)
        {
            if (id < 0)
            {
                const auto a = (size_t) m.src[(size_t) (-1 - id)], b = (size_t) m.dst[(size_t) (-1 - id)];
                g.setColour (fogged (lit (bondColour.interpolatedWith (heavyColour, 0.4f * (weight (a) + weight (b))).interpolatedWith (strikeColour, 0.5f * (struck[a] + struck[b])), 0.5f * (u[a] + u[b])), 0.5f * (pts[a].fog + pts[b].fog) * (m.link[(size_t) (-1 - id)] ? 0.2f + 0.8f * m.fold : 1.f))); // cross-links fade as they loosen
                const auto gap = pts[b].pos - pts[a].pos; const float len = gap.getDistanceFromOrigin(), ra = 0.85f * pts[a].radius, rb = 0.85f * pts[b].radius;
                if (len <= ra + rb) continue; // end the bond at each ball's surface
                g.drawLine ({ pts[a].pos + gap * (ra / len), pts[b].pos - gap * (rb / len) }, juce::jmax (1.f, (m.weak[(size_t) (-1 - id)] ? 0.1f : 0.35f) * (pts[a].radius + pts[b].radius) * 0.5f));
            }
            else
            {
                const auto& p = pts[(size_t) id];
                g.drawImage (ball (m.element[(size_t) id], u[(size_t) id], p.fog, struck[(size_t) id], weight ((size_t) id)), juce::Rectangle<float> (2 * p.radius, 2 * p.radius).withCentre (p.pos));
            }
        }
        for (auto& r : rings()) ring (g, r); // always visible, even from behind
        if (ringing && walk.size() > 1) for (int side = 0; side < (walkBoth ? 2 : 1); ++side) // where the latest note is being listened to
        {
            const float at = (float) mol::driftPosition (walkDrift, now() - walkStart) * (float) (walk.size() - 1), x = side ? (float) (walk.size() - 1) - at : at; const auto k = (size_t) juce::jlimit (0, (int) walk.size() - 2, (int) x);
            const auto a = pts[(size_t) walk[k]].pos, b = pts[(size_t) walk[k + 1]].pos; g.setColour (listenColour); g.fillEllipse (juce::Rectangle<float> (11, 11).withCentre (a + (b - a) * (x - (float) k)));
        }
        g.setFont (look::font (13)); g.setColour (look::dim); g.drawText (hint, getLocalBounds().reduced (16, 8).removeFromBottom (24).withTrimmedRight (220), juce::Justification::centredLeft);
    }

    void mouseMove (const juce::MouseEvent& e) override { const juce::ScopedLock sl (lock); setMouseCursor (ready() && ringAt (e.position) != nullptr ? juce::MouseCursor::DraggingHandCursor : juce::MouseCursor::NormalCursor); }
    void mouseDown (const juce::MouseEvent& e) override
    {
        const juce::ScopedLock sl (lock); lastDrag = e.position; carried = ready() && ! e.mods.isPopupMenu() ? ringAt (e.position) : nullptr; if (carried != nullptr) carried->beginChangeGesture();
    }
    void mouseDrag (const juce::MouseEvent& e) override
    {
        if (! e.mouseWasDraggedSinceMouseDown()) return;
        if (carried == nullptr) { rotate (e.position - lastDrag); lastDrag = e.position; return; }
        const juce::ScopedLock sl (lock); if (ready()) if (const int j = atomNear (e.position); j >= 0) moveTo (*carried, j);
    }
    void mouseUp (const juce::MouseEvent& e) override
    {
        const bool dragged = e.mouseWasDraggedSinceMouseDown(); if (carried != nullptr) { carried->endChangeGesture(); carried = nullptr; if (dragged) return; }
        if (dragged) return;
        const juce::ScopedLock sl (lock); if (! ready()) return;
        if (const int j = atomNear (e.position); j >= 0)
        {
            auto* p = state.getParameter (! e.mods.isPopupMenu() ? "strike" : e.mods.isShiftDown() && value ("stereo") > 0.5f ? "listenRight" : "listen");
            p->beginChangeGesture(); moveTo (*p, j); p->endChangeGesture();
        }
    }
    void mouseWheelMove (const juce::MouseEvent&, const juce::MouseWheelDetails& w) override { setZoom (zoom * std::exp (w.deltaY)); }
    void mouseMagnify (const juce::MouseEvent&, float f) override { setZoom (zoom * f); }

    void rotate (juce::Point<float> pixels)
    {
        const float cy = std::cos (pixels.x * 0.01f), sy = std::sin (pixels.x * 0.01f), cx = std::cos (pixels.y * 0.01f), sx = std::sin (pixels.y * 0.01f);
        turn = times ({ 1, 0, 0, 0, cx, -sx, 0, sx, cx }, times ({ cy, 0, sy, 0, 1, 0, -sy, 0, cy }, turn)); repaint();
    }
    void setZoom (float z) { zoom = juce::jlimit (0.5f, 6.f, z); repaint(); }
    // The atom under the pointer, preferring those in front; the nearest one within reach otherwise; -1 for empty space.
    int atomNear (juce::Point<float> at)
    {
        project(); int front = -1, close = -1; float depth = -1e9f, reach = 24.f;
        for (size_t j = 0; j < pts.size(); ++j)
        {
            const float d = pts[j].pos.getDistanceFrom (at);
            if (d <= pts[j].radius && pts[j].depth > depth) { depth = pts[j].depth; front = (int) j; }
            if (d < reach) { reach = d; close = (int) j; }
        }
        return front >= 0 ? front : close;
    }
    juce::Point<float> positionOf (int atom) { project(); return pts[(size_t) atom].pos; }
    int atomCount() { project(); return (int) pts.size(); }
    float radiusOf (int atom) { project(); return pts[(size_t) atom].radius; }
    void setMoving (bool b) { move.setToggleState (b, juce::sendNotificationSync); }

private:
    using Matrix = std::array<float, 9>;
    struct Point { juce::Point<float> pos; float depth = 0, radius = 1, fog = 1; };
    static constexpr int glowSteps = 12, fogSteps = 8, tintSteps = 6, heavySteps = 2; // glow -12..12

    static Matrix start() { return { 1, 0, 0, 0, 1, 0, 0, 0, 1 }; }
    static Matrix times (const Matrix& a, const Matrix& b)
    {
        Matrix r {}; for (size_t i = 0; i < 3; ++i) for (size_t j = 0; j < 3; ++j) for (size_t k = 0; k < 3; ++k) r[i * 3 + j] += a[i * 3 + k] * b[k * 3 + j];
        return r;
    }
    static double now() { return juce::Time::getMillisecondCounterHiRes() * 0.001; }
    float value (const char* id) const { return state.getRawParameterValue (id)->load(); }
    const mol::Molecule* chosen() const { return finder ((int) value ("molecule"), value ("realAtoms") > 0.5f); }
    bool ready() const { return chosen() != nullptr; }
    const mol::Molecule& current() const { return *chosen(); }

    static float glow (float amount) { return std::tanh (1.3f * lifted (amount)); }
    static float lifted (float amount) { return std::pow (std::abs (amount), 0.65f); } // makes the most of faint waves, which have spread out over many atoms
    static juce::Colour lit (juce::Colour base, float amount) { return base.interpolatedWith (amount > 0 ? plusColour : minusColour, glow (amount)); }
    static juce::Colour fogged (juce::Colour c, float fog) { return ink.interpolatedWith (c, fog); }
    // The rings marking where the molecule is struck and listened to. They can be dragged from atom to atom.
    struct Ring { juce::RangedAudioParameter* parameter; int atom; float radius; juce::Colour colour; const char* name; };
    std::vector<Ring> rings()
    {
        const auto& m = current(); std::vector<Ring> r; auto add = [&] (const char* id, juce::Colour c, float gap, const char* name) { const int a = m.atomAt (value (id)); r.push_back ({ state.getParameter (id), a, std::max (5.f, pts[(size_t) a].radius) + gap, c, name }); };
        const bool two = value ("stereo") > 0.5f; if (two) add ("listenRight", listenColour, 8, "R"); add ("listen", listenColour, 8, two ? "L" : ""); add ("strike", strikeColour, 4, ""); return r;
    }
    juce::RangedAudioParameter* ringAt (juce::Point<float> at)
    {
        project(); juce::RangedAudioParameter* best = nullptr; float reach = 5; // how far outside a ring still counts
        for (auto& r : rings()) if (const float d = pts[(size_t) r.atom].pos.getDistanceFrom (at) - r.radius; d <= reach) { reach = std::min (d, reach); best = r.parameter; }
        return best;
    }
    void moveTo (juce::RangedAudioParameter& p, int atom) { p.setValueNotifyingHost ((float) atom / (float) (current().n - 1)); repaint(); }
    void ring (juce::Graphics& g, const Ring& r) const
    {
        const auto at = pts[(size_t) r.atom].pos; g.setColour (r.colour); g.drawEllipse (juce::Rectangle<float> (2 * r.radius, 2 * r.radius).withCentre (at), 2.5f);
        if (r.name[0] != 0) { g.setFont (look::font (13, true)); g.drawText (r.name, juce::Rectangle<float> (16, 16).withCentre (at + juce::Point<float> (r.name[0] == 'L' ? -r.radius - 10 : r.radius + 10, 0)), juce::Justification::centred); }
    }
    const juce::Image& ball (int element, float amount, float fog, float tint, float heavy) // a shaded sphere, drawn the first time it is needed
    {
        element = element == 7 ? 7 : std::min (element, 6); auto& set = balls[(size_t) element]; if (set.empty()) set.resize ((size_t) ((heavySteps + 1) * (tintSteps + 1) * fogSteps * (2 * glowSteps + 1)));
        const float t = glow (amount); const int k = juce::roundToInt ((amount < 0 ? -t : t) * glowSteps), f = juce::jlimit (0, fogSteps - 1, juce::roundToInt (fog * fogSteps) - 1), o = juce::jlimit (0, tintSteps, juce::roundToInt (tint * tintSteps)), h = juce::jlimit (0, heavySteps, juce::roundToInt (heavy * heavySteps));
        auto& im = set[(size_t) (((h * (tintSteps + 1) + o) * fogSteps + f) * (2 * glowSteps + 1) + k + glowSteps)]; if (im.isValid()) return im;
        const int size = 48; im = juce::Image (juce::Image::ARGB, size, size, true); juce::Image::BitmapData px (im, juce::Image::BitmapData::writeOnly);
        const float lightUp = (float) std::abs (k) / glowSteps; const auto base = elementColours[(size_t) element].interpolatedWith (heavyColour, 0.9f * (float) h / heavySteps).interpolatedWith (strikeColour, 0.9f * (float) o / tintSteps).interpolatedWith (k > 0 ? plusColour : minusColour, lightUp);
        for (int y = 0; y < size; ++y) for (int x = 0; x < size; ++x)
        {
            const float dx = ((float) x + .5f) / (size / 2) - 1, dy = ((float) y + .5f) / (size / 2) - 1, d = std::sqrt (dx * dx + dy * dy); if (d >= 1) continue;
            const float z = std::sqrt (1 - d * d), light = juce::jlimit (0.f, 1.f, -0.45f * dx - 0.55f * dy + 0.7f * z);
            const auto c = base.withMultipliedBrightness (juce::jmap (light, 0.3f + 0.5f * lightUp, 1.f)).interpolatedWith (juce::Colours::white, 0.6f * std::pow (light, 24.f)); // lit atoms shine even in shadow
            px.setPixelColour (x, y, fogged (c, (float) (f + 1) / fogSteps).withAlpha (juce::jlimit (0.f, 1.f, (1 - d) * size / 4)));
        }
        return im;
    }
    void findStruck (const mol::Molecule& m) // how much of a broad strike each atom takes, 0..1, to tint it orange
    {
        const int atom = m.atomAt (value ("strike")); const float width = value ("width"); if (struckFor == std::make_tuple (m.id, atom, width) && struck.size() == (size_t) m.n) return;
        struckFor = { m.id, atom, width }; if (mol::strikeReach (width) < 0.001f) { struck.assign ((size_t) m.n, 0.f); return; } // one atom: its ring says it all
        mol::strikeShares (m, atom, width, struck); const float most = *std::max_element (struck.begin(), struck.end()); for (float& x : struck) x = std::pow (x / most, 0.4f);
    }
    void project()
    {
        const auto& m = current();
        if (m.id != shown)
        {
            shown = m.id; vibration.clear(); walk.clear(); u.assign ((size_t) m.n, 0.f); size = 0.01f; bond = 0; float thick = 0, tall = 0;
            for (size_t j = 0; j < (size_t) m.n; ++j) { const auto* x = &m.xyz[3 * j]; size = std::max (size, std::sqrt (x[0] * x[0] + x[1] * x[1] + x[2] * x[2])); thick = std::max (thick, std::abs (x[2])); tall = std::max (tall, std::abs (x[1])); }
            for (size_t q = 0; q < (size_t) m.e; ++q) { const auto *a = &m.xyz[3 * (size_t) m.src[q]], *b = &m.xyz[3 * (size_t) m.dst[q]]; bond += std::sqrt ((a[0]-b[0])*(a[0]-b[0]) + (a[1]-b[1])*(a[1]-b[1]) + (a[2]-b[2])*(a[2]-b[2])) / (float) m.e; }
            flat = thick < 0.1f * size; thin = flat && tall < 0.1f * size; outward.assign (3 * (size_t) m.n, 0.f);
            if (! flat) for (size_t j = 0; j < (size_t) m.n; ++j) // which way each atom moves: away from the middle of its own neighbourhood, so out of the surface or across the chain
            {
                float mid[3] {}, all = 0; const float* x = &m.xyz[3 * j]; auto* o = &outward[3 * j]; const float reach = 2.5f * bond;
                for (size_t i = 0; i < (size_t) m.n; ++i) { const float* y = &m.xyz[3 * i]; const float d2 = (y[0]-x[0])*(y[0]-x[0]) + (y[1]-x[1])*(y[1]-x[1]) + (y[2]-x[2])*(y[2]-x[2]), w = d2 > 9 * reach * reach ? 0.f : std::exp (-0.5f * d2 / (reach * reach)); all += w; for (size_t c = 0; c < 3; ++c) mid[c] += w * y[c]; }
                float len = 0; for (size_t c = 0; c < 3; ++c) { o[c] = x[c] - mid[c] / all; len += o[c] * o[c]; } len = std::sqrt (len) + 0.15f * bond; for (size_t c = 0; c < 3; ++c) o[c] /= len;
            }
        }
        if (u.size() != (size_t) m.n) u.assign ((size_t) m.n, 0.f);
        const auto area = getLocalBounds().toFloat().reduced (20, 30); const auto c = area.getCentre(); const float scale = 0.94f * zoom * std::min (area.getWidth(), area.getHeight()) / 2 / size;
        const float heat = value ("temperature"), swelling = value ("isotope"), clock = (float) std::fmod (now(), 1000.0); pts.resize ((size_t) m.n);
        for (size_t j = 0; j < (size_t) m.n; ++j)
        {
            std::array<float, 3> x { m.xyz[3 * j], m.xyz[3 * j + 1], m.xyz[3 * j + 2] };
            if (move.getToggleState()) // flat sheets flex like a drum skin, and straight chains wave from side to side like a string
            {
                const float by = (flat ? 0.6f : 0.3f) * bond * std::copysign (std::tanh (0.7f * lifted (u[j])), u[j]);
                if (thin) x[1] += by; else if (flat) x[2] += by; else for (size_t c = 0; c < 3; ++c) x[c] += outward[3 * j + c] * by;
            }
            if (heat > 0) for (size_t c = 0; c < 3; ++c) x[c] += 0.12f * heat * bond * std::sin (clock * (4 + (float) ((j * 7 + c * 3) % 11) * 0.4f) + (float) ((j * 13 + c * 29) % 63) * 0.1f); // a gentle shiver, each atom its own
            const auto& t = turn; const float X = t[0]*x[0]+t[1]*x[1]+t[2]*x[2], Y = t[3]*x[0]+t[4]*x[1]+t[5]*x[2], Z = t[6]*x[0]+t[7]*x[1]+t[8]*x[2];
            const float near = 3 * size / (3 * size - Z); auto& p = pts[j];
            p.pos = { c.x + X * scale * near, c.y + Y * scale * near }; p.depth = Z; p.radius = juce::jmax (1.8f, (m.element[j] == 1 ? 0.2f : m.element[j] >= 4 ? 0.4f : 0.3f) * bond * scale * near) * (m.heavy.empty() ? 1.f : 1 + m.heavy[j] * (0.25f + 0.45f * swelling)); // small H, large S and P; heavier isotopes swell
            p.fog = juce::jlimit (0.3f, 1.f, 0.7f + 0.35f * Z / size);
        }
    }
    void follow (const mol::Molecule& m, const mol::Strike& s) // the listeners' way through the molecule, exactly as the sound takes it
    {
        const int l = m.atomAt (s.settings.listen), r = s.settings.listenRight < 0 ? l : m.atomAt (s.settings.listenRight); walk.clear(); walkDrift = s.settings.drift; walkStart = s.seconds; walkBoth = l != r;
        if (walkDrift > 0) { way.find (m, l, walkBoth ? r : s.atom); walk = way.path; }
    }
    void timerCallback() override
    {
        const juce::ScopedLock sl (lock);
        if (! ready()) { for (mol::Strike s; queue.pop (s);) {} if (shown != 0) { shown = 0; repaint(); } return; }
        const auto& m = current(); if (m.id != shown) { project(); repaint(); } // clears the old molecule's vibration
        for (mol::Strike s; queue.pop (s);) if (s.molecule == m.id || s.ends) { vibration.add (m, s); ringing = true; if (! s.ends) follow (m, s); }
        const std::array<float, 6> v { value ("molecule"), value ("strike"), value ("listen"), value ("listenRight"), value ("stereo"), value ("width") };
        if (ringing || v != seen || (value ("temperature") > 0 && (skip = ! skip))) { seen = v; repaint(); }
    }

    juce::AudioProcessorValueTreeState& state; StrikeQueue& queue; Finder finder; juce::CriticalSection& lock; 
    uint64_t shown = 0; mol::Vibration vibration; std::vector<float> u; std::vector<Point> pts;
    std::vector<std::pair<float, int>> order; std::array<std::vector<juce::Image>, 6 + 2> balls; // one set per element colour
    std::array<float, 6> seen {}; std::vector<float> struck; std::tuple<uint64_t, int, float> struckFor {}; std::vector<int> walk; mol::PathFinder way; std::vector<float> outward; float walkDrift = 0; double walkStart = 0; bool walkBoth = false; juce::RangedAudioParameter* carried = nullptr;
    const juce::String hint { "Click an atom to strike there. Drag the rings to move them, or drag anywhere else to turn." };
    Matrix turn = start(); float zoom = 1, size = 1, bond = 1; bool flat = false, thin = false, skip = false, ringing = false; juce::Point<float> lastDrag;
    juce::TextButton reset { "Reset view" }; juce::ToggleButton move { "Move atoms" };
};
