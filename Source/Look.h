// How the window looks: colours, knobs, buttons and menus.
#pragma once
#include <juce_audio_utils/juce_audio_utils.h>

namespace look
{
// Orange is everything about exciting the molecule, blue everything about listening to it, as on the rings in the picture.
inline const juce::Colour ink { 0xff14181d }, panel { 0xff1b2127 }, line { 0xff2e363e }, dim { 0xff93a0ac }, text { 0xffe9edf1 },
    excite { 0xffff9f43 }, listen { 0xff4fc3f7 }, ringing { 0xffff6fb1 }, molecule { 0xffb7a6ff };

inline juce::Font font (float height, bool strong = false)
{
    static const juce::String face = juce::Font::findAllTypefaceNames().contains ("Avenir Next") ? "Avenir Next" : juce::Font::getDefaultSansSerifFontName();
    const juce::String style = strong ? (face == "Avenir Next" ? "Demi Bold" : "Bold") : (face == "Avenir Next" ? "Medium" : "Regular");
   #if JUCE_MAJOR_VERSION >= 8
    return juce::Font (juce::FontOptions (face, style, height));
   #else
    return juce::Font (face, style, height);
   #endif
}

class Style : public juce::LookAndFeel_V4
{
public:
    Style()
    {
        setColour (juce::ResizableWindow::backgroundColourId, ink); setColour (juce::Label::textColourId, dim);
        setColour (juce::PopupMenu::backgroundColourId, panel); setColour (juce::PopupMenu::textColourId, text); setColour (juce::PopupMenu::headerTextColourId, dim);
        setColour (juce::PopupMenu::highlightedBackgroundColourId, line); setColour (juce::PopupMenu::highlightedTextColourId, text);
        setColour (juce::Slider::textBoxTextColourId, text); setColour (juce::Slider::textBoxOutlineColourId, juce::Colours::transparentBlack);
        setColour (juce::TextEditor::backgroundColourId, ink); setColour (juce::TextEditor::textColourId, text); setColour (juce::TextEditor::focusedOutlineColourId, dim);
        setColour (juce::TooltipWindow::backgroundColourId, line); setColour (juce::TooltipWindow::textColourId, text); setColour (juce::TooltipWindow::outlineColourId, line);
    }
    void drawRotarySlider (juce::Graphics& g, int x, int y, int w, int h, float pos, float from, float to, juce::Slider& s) override
    {
        const auto area = juce::Rectangle<int> (x, y, w, h).toFloat().reduced (5); const float r = std::min (28.f, std::min (area.getWidth(), area.getHeight()) / 2); const auto c = area.getCentre(); const float at = from + pos * (to - from);
        const bool on = s.isEnabled(); const auto colour = on ? s.findColour (juce::Slider::rotarySliderFillColourId) : line; const juce::PathStrokeType stroke (3.5f, juce::PathStrokeType::curved, juce::PathStrokeType::rounded);
        juce::Path track, value; track.addCentredArc (c.x, c.y, r, r, 0, from, to, true); g.setColour (line); g.strokePath (track, stroke);
        if (at - from > 0.01f && on) { value.addCentredArc (c.x, c.y, r, r, 0, from, at, true); g.setColour (s.isMouseOverOrDragging() ? colour.brighter (0.25f) : colour); g.strokePath (value, stroke); }
        g.setColour (on ? text : line); g.fillEllipse (juce::Rectangle<float> (5, 5).withCentre (c.getPointOnCircumference (r - 9, at)));
    }
    juce::Label* createSliderTextBox (juce::Slider& s) override { auto* l = LookAndFeel_V4::createSliderTextBox (s); l->setFont (font (14)); return l; }
    juce::Font getLabelFont (juce::Label& l) override { return l.getFont(); }
    // The molecule's name is the title of the window, so its menu is drawn as large text
    void drawComboBox (juce::Graphics& g, int w, int h, bool, int, int, int, int, juce::ComboBox& b) override
    {
        const float x = std::min ((float) w - 16, 12 + juce::GlyphArrangement::getStringWidth (getComboBoxFont (b), b.getText())), y = (float) h / 2 + 1;
        juce::Path p; p.startNewSubPath (x, y - 3); p.lineTo (x + 5, y + 2.5f); p.lineTo (x + 10, y - 3); g.setColour (b.isMouseOver (true) ? text : dim); g.strokePath (p, juce::PathStrokeType (2.f, juce::PathStrokeType::curved, juce::PathStrokeType::rounded));
    }
    juce::Font getComboBoxFont (juce::ComboBox&) override { return font (26, true); }
    void positionComboBoxText (juce::ComboBox& b, juce::Label& l) override { l.setBounds (0, 0, b.getWidth() - 18, b.getHeight()); l.setFont (getComboBoxFont (b)); l.setBorderSize ({ 0, 0, 0, 0 }); l.setColour (juce::Label::textColourId, text); l.setMinimumHorizontalScale (0.7f); }
    juce::Font getPopupMenuFont() override { return font (15); }
    void drawPopupMenuSectionHeader (juce::Graphics& g, const juce::Rectangle<int>& r, const juce::String& t) override { g.setFont (font (13, true)); g.setColour (dim); g.drawText (t, r.reduced (12, 0).withTrimmedTop (6), juce::Justification::centredLeft); }
    void drawButtonBackground (juce::Graphics& g, juce::Button& b, const juce::Colour&, bool over, bool down) override
    {
        const auto r = b.getLocalBounds().toFloat().reduced (0.5f); const bool on = b.getToggleState();
        if (on || over || down) { g.setColour (on ? b.findColour (juce::TextButton::buttonOnColourId).withAlpha (0.18f) : line.withAlpha (down ? 1.f : 0.6f)); g.fillRoundedRectangle (r, 5); }
    }
    void drawButtonText (juce::Graphics& g, juce::TextButton& b, bool over, bool) override
    {
        g.setFont (font (14, b.getToggleState())); g.setColour (b.getToggleState() ? b.findColour (juce::TextButton::buttonOnColourId) : over ? text : dim); g.drawFittedText (b.getButtonText(), b.getLocalBounds(), juce::Justification::centred, 1);
    }
    void drawToggleButton (juce::Graphics& g, juce::ToggleButton& b, bool over, bool) override
    {
        const bool on = b.getToggleState(); const auto colour = b.findColour (juce::ToggleButton::tickColourId); auto r = b.getLocalBounds().toFloat(); const auto pill = r.removeFromLeft (28).withSizeKeepingCentre (26, 14);
        g.setColour (on ? colour.withAlpha (0.35f) : line); g.fillRoundedRectangle (pill, 7); g.setColour (on ? colour : dim); g.fillEllipse (juce::Rectangle<float> (10, 10).withCentre ({ on ? pill.getRight() - 7 : pill.getX() + 7, pill.getCentreY() }));
        g.setFont (font (14)); g.setColour (over || on ? text : dim); g.drawText (b.getButtonText(), r.withTrimmedLeft (6), juce::Justification::centredLeft);
    }
    juce::Rectangle<int> getTooltipBounds (const juce::String& t, juce::Point<int> p, juce::Rectangle<int> a) override { return LookAndFeel_V4::getTooltipBounds (t, p, a); }
};

class Keys : public juce::MidiKeyboardComponent
{
public:
    using juce::MidiKeyboardComponent::MidiKeyboardComponent;
    void drawBlackNote (int, juce::Graphics& g, juce::Rectangle<float> r, bool down, bool over, juce::Colour) override
    {
        g.setColour (ink); g.fillRect (r); g.setColour (down ? excite.darker (0.25f) : over ? line.brighter (0.3f) : juce::Colour (0xff2a323a)); g.fillRoundedRectangle (r.reduced (1, 0).withTrimmedBottom (2).withTrimmedTop (-4), 2);
    }
};

// A row of buttons of which one is chosen, linked to a parameter.
class Choice : public juce::Component
{
public:
    Choice (juce::RangedAudioParameter& p, const juce::StringArray& names, juce::Colour colour) : link (p, [this] (float v) { for (int k = 0; k < buttons.size(); ++k) buttons[k]->setToggleState (k == juce::roundToInt (v), juce::dontSendNotification); })
    {
        for (int k = 0; k < names.size(); ++k)
        {
            auto* b = buttons.add (new juce::TextButton (names[k])); b->setColour (juce::TextButton::buttonOnColourId, colour); b->onClick = [this, k] { link.setValueAsCompleteGesture ((float) k); }; addAndMakeVisible (b);
        }
        link.sendInitialUpdate();
    }
    void setTooltips (const juce::StringArray& t) { for (int k = 0; k < buttons.size(); ++k) buttons[k]->setTooltip (t[k]); }
    void paint (juce::Graphics& g) override { g.setColour (line); g.drawRoundedRectangle (getLocalBounds().toFloat().reduced (0.5f), 6, 1); }
    void resized() override { auto r = getLocalBounds().reduced (2); const int n = buttons.size(); for (int k = 0; k < n; ++k) buttons[k]->setBounds (r.removeFromLeft (r.getWidth() / (n - k))); }
    juce::OwnedArray<juce::TextButton> buttons;
private:
    juce::ParameterAttachment link;
};
}
