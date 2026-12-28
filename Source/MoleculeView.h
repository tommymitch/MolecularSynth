// Rotatable 3D molecule drawn with ordinary JUCE 2D graphics. Drag turns it, scroll or pinch zooms,
// click sets the strike atom, right-click sets the listening atom. Atoms glow as they vibrate.
#pragma once
#include <juce_audio_utils/juce_audio_utils.h>
#include "PdbLoader.h"
#include "Vibration.h"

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
    static inline const juce::Colour ink { 0xff14181d }, bondColour { 0xff7d8a98 }, atomColour { 0xffc4ccd4 },
        strikeColour { 0xffff9f43 }, listenColour { 0xff4fc3f7 }, plusColour { 0xffff3d9a }, minusColour { 0xff35e08a };
    static inline const std::vector<juce::Colour> elementColours { atomColour, juce::Colour (0xffffffff), juce::Colour (0xff5b7cff), // C H N O S P
                                                                    juce::Colour (0xffff5544), juce::Colour (0xffffd93b), juce::Colour (0xffff8c1a), juce::Colour (0xffb98cff) }; // violet: anything else

    // Finds a molecule by menu position and real atoms on / off. May return nullptr: nothing loaded yet.
    using Finder = std::function<const mol::Molecule* (int, bool)>;
    // Hold the lock while using a molecule, as loading a file replaces it.
    MoleculeView (juce::AudioProcessorValueTreeState& s, StrikeQueue& q, Finder f, juce::CriticalSection& l, std::function<juce::String()> t) : state (s), queue (q), finder (f), lock (l), caption (t)
    {
        setComponentID ("moleculeView"); setOpaque (true);
        for (mol::Strike old; queue.pop (old);) {} // ignore anything played while the window was closed
        for (auto* b : std::initializer_list<juce::Button*> { &reset, &move, &real }) addAndMakeVisible (b);
        realLink = std::make_unique<juce::AudioProcessorValueTreeState::ButtonAttachment> (state, "realAtoms", real);
        real.setTooltip ("On: real atomic masses and bond strengths. Off: shape only.");
        reset.onClick = [this] { turn = start(); zoom = 1; repaint(); };
        move.setToggleState (state.state.getProperty ("moveAtoms", false), juce::dontSendNotification);
        move.onClick = [this] { state.state.setProperty ("moveAtoms", move.getToggleState(), nullptr); repaint(); };
        startTimerHz (60);
    }
    void resized() override { auto r = getLocalBounds().reduced (6).removeFromTop (24); reset.setBounds (r.removeFromRight (90)); real.setBounds (r.removeFromLeft (110)); move.setBounds (r.removeFromLeft (120)); }

    void paint (juce::Graphics& g) override
    {
        const juce::ScopedLock sl (lock); g.fillAll (ink); g.setFont (14.f); g.setColour (juce::Colours::lightgrey);
        const auto text = caption(); g.drawText (text, getLocalBounds().reduced (8).removeFromTop (20).withTrimmedLeft (225).withTrimmedRight (95), juce::Justification::centredRight);
        if (! ready()) { g.drawText ("Press Load... to open a PDB file, or drop one here", getLocalBounds(), juce::Justification::centred); return; }
        const auto& m = current(); ringing = vibration.update (m, now(), u); project();
        order.clear();
        for (int j = 0; j < m.n; ++j) order.push_back ({ pts[(size_t) j].depth + 0.01f, j });
        for (int q = 0; q < m.e; ++q) if (m.src[(size_t) q] < m.dst[(size_t) q])
            order.push_back ({ 0.5f * (pts[(size_t) m.src[(size_t) q]].depth + pts[(size_t) m.dst[(size_t) q]].depth), -1 - q });
        std::sort (order.begin(), order.end(), [] (auto& a, auto& b) { return a.first < b.first; }); // back to front
        const int hit = strikeAtom(), ear = listenAtom();
        for (auto& [depth, id] : order)
        {
            if (id < 0)
            {
                const auto a = (size_t) m.src[(size_t) (-1 - id)], b = (size_t) m.dst[(size_t) (-1 - id)];
                g.setColour (fogged (lit (bondColour, 0.5f * (u[a] + u[b])), 0.5f * (pts[a].fog + pts[b].fog)));
                const auto gap = pts[b].pos - pts[a].pos; const float len = gap.getDistanceFromOrigin(), ra = 0.85f * pts[a].radius, rb = 0.85f * pts[b].radius;
                if (len <= ra + rb) continue; // end the bond at each ball's surface
                g.drawLine ({ pts[a].pos + gap * (ra / len), pts[b].pos - gap * (rb / len) }, juce::jmax (1.f, (m.weak[(size_t) (-1 - id)] ? 0.1f : 0.35f) * (pts[a].radius + pts[b].radius) * 0.5f));
            }
            else
            {
                const auto& p = pts[(size_t) id];
                g.drawImage (ball (m.element[(size_t) id], u[(size_t) id], p.fog), juce::Rectangle<float> (2 * p.radius, 2 * p.radius).withCentre (p.pos));
            }
        }
        ring (g, pts[(size_t) ear], listenColour, 7); ring (g, pts[(size_t) hit], strikeColour, 4); // always visible, even from behind
        g.setFont (14.f); auto r = getLocalBounds().reduced (10, 6);
        g.setColour (strikeColour); g.drawText ("Click: strike here", r, juce::Justification::bottomLeft);
        g.setColour (juce::Colours::grey); g.drawText ("Drag: turn    Scroll: zoom", r, juce::Justification::centredBottom);
        g.setColour (listenColour); g.drawText ("Right-click: listen here", r, juce::Justification::bottomRight);
    }

    void mouseDown (const juce::MouseEvent& e) override { lastDrag = e.position; }
    void mouseDrag (const juce::MouseEvent& e) override
    {
        if (! e.mouseWasDraggedSinceMouseDown()) return;
        rotate (e.position - lastDrag); lastDrag = e.position;
    }
    void mouseUp (const juce::MouseEvent& e) override
    {
        if (e.mouseWasDraggedSinceMouseDown()) return;
        const juce::ScopedLock sl (lock); if (! ready()) return;
        if (const int j = atomNear (e.position); j >= 0)
        {
            auto* p = state.getParameter (e.mods.isPopupMenu() ? "listen" : "strike");
            p->beginChangeGesture(); p->setValueNotifyingHost ((float) j / (float) (current().n - 1)); p->endChangeGesture(); repaint();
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
    static constexpr int glowSteps = 12, fogSteps = 8; // glow -12..12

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
    int strikeAtom() const { return current().atomAt (value ("strike")); }
    int listenAtom() const { return current().atomAt (value ("listen")); }

    static juce::Colour lit (juce::Colour base, float amount) { return base.interpolatedWith (amount > 0 ? plusColour : minusColour, std::tanh (1.4f * std::abs (amount))); }
    static juce::Colour fogged (juce::Colour c, float fog) { return ink.interpolatedWith (c, fog); }
    static void ring (juce::Graphics& g, const Point& p, juce::Colour c, float gap)
    {
        const float r = p.radius + gap; g.setColour (c); g.drawEllipse (juce::Rectangle<float> (2 * r, 2 * r).withCentre (p.pos), 2.5f);
    }
    void makeBalls (size_t element) // shaded spheres, drawn the first time each element appears
    {
        const int size = 48; const auto rgb = [] (juce::Colour c, float l) { return c.withMultipliedBrightness (l); };
        for (int f = 0; f < fogSteps; ++f) for (int k = -glowSteps; k <= glowSteps; ++k)
        {
            juce::Image im (juce::Image::ARGB, size, size, true);
            { juce::Image::BitmapData px (im, juce::Image::BitmapData::writeOnly);
              const float amount = (float) std::abs (k) / glowSteps; const auto base = elementColours[element].interpolatedWith (k > 0 ? plusColour : minusColour, amount);
              for (int y = 0; y < size; ++y) for (int x = 0; x < size; ++x)
              {
                  const float dx = ((float) x + .5f) / (size / 2) - 1, dy = ((float) y + .5f) / (size / 2) - 1, d = std::sqrt (dx * dx + dy * dy); if (d >= 1) continue;
                  const float z = std::sqrt (1 - d * d), light = juce::jlimit (0.f, 1.f, -0.45f * dx - 0.55f * dy + 0.7f * z);
                  auto c = rgb (base, juce::jmap (light, 0.3f + 0.5f * amount, 1.f)).interpolatedWith (juce::Colours::white, 0.6f * std::pow (light, 24.f)); // lit atoms shine even in shadow
                  px.setPixelColour (x, y, fogged (c, (float) (f + 1) / fogSteps).withAlpha (juce::jlimit (0.f, 1.f, (1 - d) * size / 4)));
              } }
            balls[element].push_back (im);
        }
    }
    const juce::Image& ball (int element, float amount, float fog)
    {
        element = std::min (element, 6); auto& set = balls[(size_t) element]; if (set.empty()) makeBalls ((size_t) element);
        const float t = std::tanh (1.4f * std::abs (amount)); const int k = juce::roundToInt ((amount < 0 ? -t : t) * glowSteps), f = juce::jlimit (0, fogSteps - 1, juce::roundToInt (fog * fogSteps) - 1);
        return set[(size_t) (f * (2 * glowSteps + 1) + k + glowSteps)];
    }
    void project()
    {
        const auto& m = current();
        if (m.id != shown)
        {
            shown = m.id; vibration.clear(); u.assign ((size_t) m.n, 0.f); size = 0.01f; bond = 0; float thick = 0;
            for (size_t j = 0; j < (size_t) m.n; ++j) { const auto* x = &m.xyz[3 * j]; size = std::max (size, std::sqrt (x[0] * x[0] + x[1] * x[1] + x[2] * x[2])); thick = std::max (thick, std::abs (x[2])); }
            for (size_t q = 0; q < (size_t) m.e; ++q) { const auto *a = &m.xyz[3 * (size_t) m.src[q]], *b = &m.xyz[3 * (size_t) m.dst[q]]; bond += std::sqrt ((a[0]-b[0])*(a[0]-b[0]) + (a[1]-b[1])*(a[1]-b[1]) + (a[2]-b[2])*(a[2]-b[2])) / (float) m.e; }
            flat = thick < 0.1f * size;
        }
        if (u.size() != (size_t) m.n) u.assign ((size_t) m.n, 0.f);
        const auto area = getLocalBounds().toFloat().reduced (20, 26); const auto c = area.getCentre(); const float scale = 0.94f * zoom * std::min (area.getWidth(), area.getHeight()) / 2 / size;
        pts.resize ((size_t) m.n);
        for (size_t j = 0; j < (size_t) m.n; ++j)
        {
            std::array<float, 3> x { m.xyz[3 * j], m.xyz[3 * j + 1], m.xyz[3 * j + 2] };
            if (move.getToggleState()) // sheets and chains flex like a drum skin; the rest swell in and out
            {
                const float by = 0.8f * bond * std::tanh (u[j]), len = std::sqrt (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]) + 1e-6f;
                if (flat) x[2] += by; else for (auto& v : x) v += v / len * by;
            }
            const auto& t = turn; const float X = t[0]*x[0]+t[1]*x[1]+t[2]*x[2], Y = t[3]*x[0]+t[4]*x[1]+t[5]*x[2], Z = t[6]*x[0]+t[7]*x[1]+t[8]*x[2];
            const float near = 3 * size / (3 * size - Z); auto& p = pts[j];
            p.pos = { c.x + X * scale * near, c.y + Y * scale * near }; p.depth = Z; p.radius = juce::jmax (1.8f, (m.element[j] == 1 ? 0.2f : m.element[j] >= 4 ? 0.4f : 0.3f) * bond * scale * near); // small H, large S and P
            p.fog = juce::jlimit (0.3f, 1.f, 0.7f + 0.35f * Z / size);
        }
    }
    void timerCallback() override
    {
        const juce::ScopedLock sl (lock); if (const auto text = caption(); text != lastCaption) { lastCaption = text; repaint(); }
        if (! ready()) { for (mol::Strike s; queue.pop (s);) {} if (shown != 0) { shown = 0; repaint(); } return; }
        const auto& m = current(); if (m.id != shown) { project(); repaint(); } // clears the old molecule's vibration
        for (mol::Strike s; queue.pop (s);) if (s.molecule == m.id) { vibration.add (m, s); ringing = true; }
        const std::array<float, 3> v { value ("molecule"), value ("strike"), value ("listen") };
        if (ringing || v != seen) { seen = v; repaint(); }
    }

    juce::AudioProcessorValueTreeState& state; StrikeQueue& queue; Finder finder; juce::CriticalSection& lock; std::function<juce::String()> caption; juce::String lastCaption;
    uint64_t shown = 0; mol::Vibration vibration; std::vector<float> u; std::vector<Point> pts;
    std::vector<std::pair<float, int>> order; std::array<std::vector<juce::Image>, 6 + 1> balls; // one set per element, the last for all the rarer ones
    std::array<float, 3> seen {};
    Matrix turn = start(); float zoom = 1, size = 1, bond = 1; bool flat = false, ringing = false; juce::Point<float> lastDrag;
    juce::TextButton reset { "Reset view" }; juce::ToggleButton move { "Move atoms" }, real { "Real atoms" };
    std::unique_ptr<juce::AudioProcessorValueTreeState::ButtonAttachment> realLink;
};
