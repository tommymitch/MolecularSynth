#include <JuceHeader.h>
#include "MoleculeView.h"

static const juce::StringArray methodNames { "Resonators", "Mass-spring", "Waveguide" };
static const juce::StringArray moleculeNames { "Graphene sheet", "Buckyball", "Nanotube", "Helicene", "Polymer chain", "Lysozyme protein",
                                                 "Dendrimer", "Diamond", "DNA double helix" };

// Every molecule as a pure shape (all atoms and bonds alike), then all of them again with real masses and bond strengths.
static const std::vector<mol::Molecule>& molecules()
{
    static const auto all = []
    {
        std::vector<mol::Molecule> v ((size_t) moleculeNames.size() * 2); const size_t count = v.size() / 2; size_t k = 0;
        for (auto* d : { BinaryData::graphene_mol, BinaryData::buckyball_mol, BinaryData::nanotube_mol,
                         BinaryData::helicene_mol, BinaryData::chain_mol, BinaryData::lysozyme_mol,
                         BinaryData::dendrimer_mol, BinaryData::diamond_mol, BinaryData::dna_mol }) { v[k].load (d, false); v[k + count].load (d, true); ++k; }
        return v;
    }();
    return all;
}

class Processor : public juce::AudioProcessor
{
public:
    Processor() : AudioProcessor (BusesProperties().withOutput ("Output", juce::AudioChannelSet::stereo())), state (*this, nullptr, "state", layout())
    {
        molecules();
        for (auto* id : { "method", "molecule", "strike", "listen", "decay", "damping", "hardness", "gain", "realAtoms" }) raw[id] = state.getRawParameterValue (id);
        method = raw["method"]; molecule = raw["molecule"]; strike = raw["strike"]; listen = raw["listen"];
        decay = raw["decay"]; damping = raw["damping"]; hardness = raw["hardness"]; gain = raw["gain"]; realAtoms = raw["realAtoms"];
    }
    static juce::AudioProcessorValueTreeState::ParameterLayout layout()
    {
        using F = juce::AudioParameterFloat; using C = juce::AudioParameterChoice; using R = juce::NormalisableRange<float>; using ID = juce::ParameterID;
        R dec (0.05f, 10.f); dec.setSkewForCentre (1.0f);
        return { std::make_unique<C> (ID { "method", 1 }, "Method", methodNames, 0), std::make_unique<C> (ID { "molecule", 1 }, "Molecule", moleculeNames, 5),
                 std::make_unique<F> (ID { "strike", 1 }, "Strike", R (0, 1), 0.12f), std::make_unique<F> (ID { "listen", 1 }, "Listen", R (0, 1), 1.0f),
                 std::make_unique<F> (ID { "decay", 1 }, "Decay", dec, 1.5f), std::make_unique<F> (ID { "damping", 1 }, "Damping", R (0, 1), 0.2f),
                 std::make_unique<F> (ID { "hardness", 1 }, "Hardness", R (0, 1), 0.5f), std::make_unique<F> (ID { "gain", 1 }, "Gain", R (-40, 6), 0.f),
                 std::make_unique<juce::AudioParameterBool> (ID { "realAtoms", 1 }, "Real atoms", true) };
    }
    void prepareToPlay (double sr, int) override
    {
        synth.prepare (sr, molecules()); level.reset (sr, 0.02); level.setCurrentAndTargetValue (juce::Decibels::decibelsToGain (gain->load()));
    }
    void releaseResources() override { synth.reset(); }
    bool isBusesLayoutSupported (const BusesLayout& l) const override
    {
        auto o = l.getMainOutputChannelSet(); return o == juce::AudioChannelSet::mono() || o == juce::AudioChannelSet::stereo();
    }
    void processBlock (juce::AudioBuffer<float>& buffer, juce::MidiBuffer& midi) override
    {
        juce::ScopedNoDenormals noDenormals;
        const int num = buffer.getNumSamples(); keyboard.processNextMidiBuffer (midi, 0, num, true);
        auto* out = buffer.getWritePointer (0); int pos = 0;
        for (const auto m : midi)
        {
            const int at = juce::jlimit (pos, num, m.samplePosition); synth.render (out + pos, at - pos); pos = at;
            const auto msg = m.getMessage();
            if (msg.isNoteOn())
            {
                mol::Settings s; s.method = (int) method->load(); s.strike = strike->load(); s.listen = listen->load();
                s.decay = decay->load(); s.damping = damping->load(); s.hardness = hardness->load();
                const int which = (int) molecule->load() + (realAtoms->load() > 0.5f ? moleculeNames.size() : 0); const auto& m3 = molecules()[(size_t) which];
                mol::Strike hit; hit.f0 = synth.noteOn (m3, s, msg.getNoteNumber(), msg.getFloatVelocity());
                hit.molecule = which; hit.atom = m3.atomAt (s.strike); hit.velocity = msg.getFloatVelocity(); hit.settings = s;
                hit.seconds = juce::Time::getMillisecondCounterHiRes() * 0.001; strikes.push (hit);
            }
            else if (msg.isAllSoundOff()) synth.reset();
        }
        synth.render (out + pos, num - pos);
        level.setTargetValue (juce::Decibels::decibelsToGain (gain->load()));
        for (int k = 0; k < num; ++k) out[k] = std::tanh (out[k] * level.getNextValue()); // soft ceiling
        for (int c = 1; c < buffer.getNumChannels(); ++c) buffer.copyFrom (c, 0, buffer, 0, 0, num);
        midi.clear();
    }
    juce::AudioProcessorEditor* createEditor() override;
    bool hasEditor() const override { return true; }
    const juce::String getName() const override { return "Molecular Synth"; }
    bool acceptsMidi() const override { return true; }
    bool producesMidi() const override { return false; }
    double getTailLengthSeconds() const override { return 10.0; }
    int getNumPrograms() override { return 1; }
    int getCurrentProgram() override { return 0; }
    void setCurrentProgram (int) override {}
    const juce::String getProgramName (int) override { return {}; }
    void changeProgramName (int, const juce::String&) override {}
    void getStateInformation (juce::MemoryBlock& d) override { if (auto x = state.copyState().createXml()) copyXmlToBinary (*x, d); }
    void setStateInformation (const void* d, int n) override
    {
        if (auto x = getXmlFromBinary (d, n)) if (x->hasTagName (state.state.getType())) state.replaceState (juce::ValueTree::fromXml (*x));
    }
    juce::AudioProcessorValueTreeState state;
    juce::MidiKeyboardState keyboard;
    StrikeQueue strikes; // for the picture
private:
    std::map<juce::String, std::atomic<float>*> raw;
    std::atomic<float> *method, *molecule, *strike, *listen, *decay, *damping, *hardness, *gain, *realAtoms;
    juce::SmoothedValue<float> level;
    mol::Synth synth;
};

class Editor : public juce::AudioProcessorEditor
{
public:
    Editor (Processor& p) : AudioProcessorEditor (p), view (p.state, p.strikes, molecules()), keys (p.keyboard, juce::MidiKeyboardComponent::horizontalKeyboard)
    {
        auto label = [this] (juce::Label& l, const juce::String& t) { l.setText (t, juce::dontSendNotification); l.setJustificationType (juce::Justification::centred); addAndMakeVisible (l); };
        method.addItemList (methodNames, 1); molecule.addItemList (moleculeNames, 1);
        label (methodLabel, "Method"); label (moleculeLabel, "Molecule");
        for (auto* c : std::initializer_list<juce::Component*> { &method, &molecule, &view, &keys }) addAndMakeVisible (c);
        methodLink = std::make_unique<Combo> (p.state, "method", method); moleculeLink = std::make_unique<Combo> (p.state, "molecule", molecule);
        const char* ids[] { "decay", "damping", "hardness", "gain" }; const char* names[] { "Decay (s)", "High damping", "Strike hardness", "Gain (dB)" };
        for (size_t k = 0; k < 4; ++k)
        {
            auto& s = knobs[k]; s.setSliderStyle (juce::Slider::RotaryHorizontalVerticalDrag); s.setTextBoxStyle (juce::Slider::TextBoxBelow, false, 64, 18);
            addAndMakeVisible (s); links[k] = std::make_unique<Slide> (p.state, ids[k], s); s.textFromValueFunction = [] (double x) { return juce::String (std::abs (x) < 0.005 ? 0.0 : x, 2); }; s.updateText(); label (labels[k], names[k]);
        }
        keys.setLowestVisibleKey (36); setResizable (true, true); setResizeLimits (560, 480, 1600, 1200); setSize (760, 620);
    }
    void paint (juce::Graphics& g) override { g.fillAll (MoleculeView::ink); }
    void resized() override
    {
        auto r = getLocalBounds().reduced (12); keys.setBounds (r.removeFromBottom (70)); r.removeFromBottom (8);
        auto top = r.removeFromTop (28); const int half = top.getWidth() / 2;
        auto l = top.removeFromLeft (half).withTrimmedRight (6); methodLabel.setBounds (l.removeFromLeft (76)); method.setBounds (l);
        moleculeLabel.setBounds (top.removeFromLeft (76)); molecule.setBounds (top);
        auto row = r.removeFromBottom (110); const int w = row.getWidth() / 4;
        for (size_t k = 0; k < 4; ++k) { auto c = row.removeFromLeft (w); labels[k].setBounds (c.removeFromTop (20)); knobs[k].setBounds (c); }
        view.setBounds (r);
    }
private:
    using Combo = juce::AudioProcessorValueTreeState::ComboBoxAttachment; using Slide = juce::AudioProcessorValueTreeState::SliderAttachment;
    MoleculeView view; juce::MidiKeyboardComponent keys; juce::ComboBox method, molecule; juce::Label methodLabel, moleculeLabel;
    std::array<juce::Slider, 4> knobs; std::array<juce::Label, 4> labels;
    std::unique_ptr<Combo> methodLink, moleculeLink; std::array<std::unique_ptr<Slide>, 4> links;
};

juce::AudioProcessorEditor* Processor::createEditor() { return new Editor (*this); }
juce::AudioProcessor* JUCE_CALLTYPE createPluginFilter() { return new Processor(); }
