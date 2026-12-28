#include <JuceHeader.h>
#include "MoleculeView.h"

static const juce::StringArray methodNames { "Resonators", "Mass-spring", "Waveguide" };
// Saved projects store a molecule's position in this list, so only ever add to the end. The menu has its own order, below.
struct Entry { const char* name; const char* data; const char* about; };
static const std::vector<Entry> library {
    { "Graphene sheet", BinaryData::graphene_mol, "a flat sheet of 680 carbon atoms" },
    { "Buckyball", BinaryData::buckyball_mol, "a cage of 60 carbon atoms" },
    { "Nanotube", BinaryData::nanotube_mol, "a short tube of 60 carbon atoms" },
    { "Helicene", BinaryData::helicene_mol, "carbon rings coiled into a spiral" },
    { "Polymer chain", BinaryData::chain_mol, "60 carbon atoms in a line" },
    { "Lysozyme", BinaryData::lysozyme_mol, "egg white enzyme: chain and sulphur bridges" },
    { "Dendrimer", BinaryData::dendrimer_mol, "a branching tree" },
    { "Diamond", BinaryData::diamond_mol, "a solid block of 200 carbon atoms" },
    { "DNA double helix", BinaryData::dna_mol, "12 base pairs" },
    { "Loaded file", nullptr, "" },
    { "Insulin", BinaryData::insulin_mol, "a small hormone, every atom" },
    { "Collagen", BinaryData::collagen_mol, "three strands wound into a rope" },
    { "Green fluorescent protein", BinaryData::gfp_mol, "a barrel from a glowing jellyfish" },
    { "Olanzapine", BinaryData::olanzapine_mol, "an antipsychotic medicine, every atom" } };
static const int loadedIndex = 9;
static const std::vector<std::pair<const char*, std::vector<int>>> menu {
    { "Carbon", { 0, 2, 1, 7, 3 } }, { "Chains and branches", { 4, 6 } }, { "Medicines", { 13 } }, { "Proteins", { 10, 11, 5, 12 } }, { "DNA", { 8 } }, { "Your own", { 9 } } };
static juce::StringArray moleculeNames() { juce::StringArray n; for (auto& e : library) n.add (e.name); return n; }

// Every molecule as a pure shape (all atoms and bonds alike), and again with real masses and bond strengths.
static const std::vector<mol::Pair>& molecules()
{
    static const auto all = [] { std::vector<mol::Pair> v (library.size()); for (size_t k = 0; k < v.size(); ++k) if (auto* d = library[k].data) { v[k].shape.load (d, false); v[k].real.load (d, true); } return v; }();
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
        return { std::make_unique<C> (ID { "method", 1 }, "Method", methodNames, 0), std::make_unique<C> (ID { "molecule", 1 }, "Molecule", moleculeNames(), 5),
                 std::make_unique<F> (ID { "strike", 1 }, "Strike", R (0, 1), 0.12f), std::make_unique<F> (ID { "listen", 1 }, "Listen", R (0, 1), 1.0f),
                 std::make_unique<F> (ID { "decay", 1 }, "Decay", dec, 1.5f), std::make_unique<F> (ID { "damping", 1 }, "Damping", R (0, 1), 0.2f),
                 std::make_unique<F> (ID { "hardness", 1 }, "Hardness", R (0, 1), 0.5f), std::make_unique<F> (ID { "gain", 1 }, "Gain", R (-40, 6), 0.f),
                 std::make_unique<juce::AudioParameterBool> (ID { "realAtoms", 1 }, "Real atoms", true) };
    }
    void prepareToPlay (double sr, int) override
    {
        synth.prepare (sr); level.reset (sr, 0.02); level.setCurrentAndTargetValue (juce::Decibels::decibelsToGain (gain->load()));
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
                const auto* found = find ((int) molecule->load(), realAtoms->load() > 0.5f); if (found == nullptr) continue; // no file loaded yet
                const auto& m3 = *found;
                mol::Strike hit; hit.f0 = synth.noteOn (m3, s, msg.getNoteNumber(), msg.getFloatVelocity());
                hit.molecule = m3.id; hit.atom = m3.atomAt (s.strike); hit.velocity = msg.getFloatVelocity(); hit.settings = s;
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
        if (auto x = getXmlFromBinary (d, n)) if (x->hasTagName (state.state.getType())) 
        {
            state.replaceState (juce::ValueTree::fromXml (*x)); mol::Structure s; const auto saved = state.state.getChildWithName ("loaded");
            if (saved.isValid() && unpack (saved["data"].toString(), s)) { s.note = saved["note"].toString().toStdString(); install (mol::build (s), saved["name"], s.note); } // under half a second, and ready before the first note
            else install (nullptr, {}, {});
        }
    }

    //== Loading PDB files ==
    // Call while holding either the audio callback lock or moleculeLock.
    const mol::Molecule* find (int index, bool real) const
    {
        if (index != loadedIndex) { const auto& p = molecules()[(size_t) index]; return real ? &p.real : &p.shape; }
        return loaded == nullptr ? nullptr : real ? &loaded->real : &loaded->shape;
    }
    // Reads and solves in the background, then swaps the new molecule in. Call from the message thread.
    void loadFile (const juce::File& file)
    {
        busy = true; problem = {}; juce::WeakReference<Processor> self (this);
        pool.addJob ([self, file, turn = ++loads]
        {
            auto s = std::make_shared<mol::Structure>(); auto pair = std::make_shared<std::unique_ptr<mol::Pair>>(); juce::String error;
            if (! file.existsAsFile()) error = "That file could not be found."; else if (file.getSize() > 60 * 1024 * 1024) error = "This file is too big.";
            else { error = mol::readPdb (file.loadFileAsString().toStdString(), *s); if (error.isEmpty()) *pair = mol::build (*s); }
            juce::MessageManager::callAsync ([self, s, pair, error, turn, name = file.getFileNameWithoutExtension()]
            {
                if (self == nullptr || self->loads != turn) return; // closed, or a newer file was chosen
                self->busy = false; if (error.isNotEmpty()) { self->problem = error; self->problemUntil = juce::Time::getMillisecondCounter() + 10000; return; }
                self->install (std::move (*pair), name, s->note);
                juce::ValueTree saved ("loaded"); saved.setProperty ("name", name, nullptr); saved.setProperty ("note", juce::String (s->note), nullptr); saved.setProperty ("data", pack (*s), nullptr);
                auto& tree = self->state.state; tree.removeChild (tree.getChildWithName ("loaded"), nullptr); tree.appendChild (saved, nullptr);
                auto* p = self->state.getParameter ("molecule"); p->beginChangeGesture(); p->setValueNotifyingHost (p->convertTo0to1 ((float) loadedIndex)); p->endChangeGesture();
                self->updateHostDisplay (juce::AudioProcessorListener::ChangeDetails().withNonParameterStateChanged (true));
            });
        });
    }
    juce::String caption() const // shown above the molecule
    {
        if (busy) return "Working out the vibrations..."; if (problem.isNotEmpty() && juce::Time::getMillisecondCounter() < problemUntil) return problem;
        const int k = (int) molecule->load(); if (k != loadedIndex) return library[(size_t) k].about;
        const juce::ScopedLock sl (moleculeLock); return loaded != nullptr ? loadedName + ": " + loadedNote : juce::String();
    }
    juce::CriticalSection moleculeLock;
    juce::AudioProcessorValueTreeState state;
    juce::MidiKeyboardState keyboard;
    StrikeQueue strikes; // for the picture
private:
    void install (std::unique_ptr<mol::Pair> next, const juce::String& name, const juce::String& note)
    {
        const juce::ScopedLock gui (moleculeLock); { const juce::ScopedLock audio (getCallbackLock()); synth.reset(); std::swap (loaded, next); }
        loadedName = name; loadedNote = note; // the old molecule is freed here, after the audio lock is released
    }
    static juce::String pack (const mol::Structure& s)
    {
        juce::MemoryOutputStream o; o.writeInt (s.size()); for (int e : s.element) o.writeInt (e); for (float m : s.mass) o.writeFloat (m); for (float x : s.xyz) o.writeFloat (x);
        o.writeInt ((int) s.bonds.size()); for (auto& b : s.bonds) { o.writeInt (b.a); o.writeInt (b.b); o.writeFloat (b.k); } return juce::Base64::toBase64 (o.getData(), o.getDataSize());
    }
    static bool unpack (const juce::String& text, mol::Structure& s) // checks everything, as saved projects can be damaged
    {
        juce::MemoryOutputStream bytes; if (! juce::Base64::convertFromBase64 (bytes, text)) return false; juce::MemoryInputStream i (bytes.getData(), bytes.getDataSize(), false);
        const int n = i.readInt(); if (n < 3 || n > mol::Molecule::maxAtoms || i.getNumBytesRemaining() < n * 20 + 4) return false;
        for (int k = 0; k < n; ++k) s.element.push_back (juce::jlimit (0, (int) mol::pdb::elements().size() - 1, i.readInt()));
        for (int k = 0; k < n; ++k) { const float m = i.readFloat(); if (! (m > 0.5f && m < 1e5f)) return false; s.mass.push_back (m); }
        for (int k = 0; k < n * 3; ++k) { const float x = i.readFloat(); if (! (std::abs (x) < 1e6f)) return false; s.xyz.push_back (x); }
        const int b = i.readInt(); if (b < n - 1 || b > n * mol::Molecule::maxSlots / 2 || i.getNumBytesRemaining() < b * 12) return false; std::vector<int> degree ((size_t) n, 0);
        for (int k = 0; k < b; ++k)
        {
            const int x = i.readInt(), y = i.readInt(); const float f = i.readFloat(); if (x < 0 || y < 0 || x >= n || y >= n || x == y || ! (f > 0 && f < 1e5f)) return false;
            if (++degree[(size_t) x] > mol::Molecule::maxSlots || ++degree[(size_t) y] > mol::Molecule::maxSlots) return false; s.bonds.push_back ({ x, y, f });
        }
        return mol::pdb::largestPiece (s).size() == n;
    }
    std::unique_ptr<mol::Pair> loaded; juce::String loadedName, loadedNote, problem; bool busy = false; juce::uint32 problemUntil = 0; int loads = 0;
    std::map<juce::String, std::atomic<float>*> raw;
    std::atomic<float> *method, *molecule, *strike, *listen, *decay, *damping, *hardness, *gain, *realAtoms;
    juce::SmoothedValue<float> level;
    mol::Synth synth;
    juce::ThreadPool pool { 1 }; // last, so that it stops first
    JUCE_DECLARE_WEAK_REFERENCEABLE (Processor)
};

class Editor : public juce::AudioProcessorEditor, public juce::FileDragAndDropTarget
{
public:
    Editor (Processor& p) : AudioProcessorEditor (p), proc (p), view (p.state, p.strikes, [&p] (int k, bool real) { return p.find (k, real); }, p.moleculeLock, [&p] { return p.caption(); }), keys (p.keyboard, juce::MidiKeyboardComponent::horizontalKeyboard)
    {
        auto label = [this] (juce::Label& l, const juce::String& t) { l.setText (t, juce::dontSendNotification); l.setJustificationType (juce::Justification::centred); addAndMakeVisible (l); };
        method.addItemList (methodNames, 1);
        for (auto& [heading, items] : menu) { molecule.addSectionHeading (heading); for (int k : items) molecule.addItem (library[(size_t) k].name, k + 1); }
        label (methodLabel, "Method"); label (moleculeLabel, "Molecule");
        for (auto* c : std::initializer_list<juce::Component*> { &method, &molecule, &view, &keys, &load }) addAndMakeVisible (c);
        load.onClick = [this]
        {
            chooser = std::make_unique<juce::FileChooser> ("Choose a PDB file", juce::File(), "*.pdb;*.ent");
            chooser->launchAsync (juce::FileBrowserComponent::openMode | juce::FileBrowserComponent::canSelectFiles, [this] (const juce::FileChooser& c) { if (c.getResult() != juce::File()) proc.loadFile (c.getResult()); });
        };
        methodLink = std::make_unique<Combo> (p.state, "method", method); // linked by item number, not position, as the menu is in its own order
        moleculeLink = std::make_unique<juce::ParameterAttachment> (*p.state.getParameter ("molecule"), [this] (float v) { molecule.setSelectedId (juce::roundToInt (v) + 1, juce::dontSendNotification); });
        molecule.onChange = [this] { if (const int id = molecule.getSelectedId(); id > 0) moleculeLink->setValueAsCompleteGesture ((float) (id - 1)); }; moleculeLink->sendInitialUpdate();
        molecule.setComponentID ("moleculeMenu");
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
        load.setBounds (top.removeFromRight (70)); top.removeFromRight (6); moleculeLabel.setBounds (top.removeFromLeft (76)); molecule.setBounds (top);
        auto row = r.removeFromBottom (110); const int w = row.getWidth() / 4;
        for (size_t k = 0; k < 4; ++k) { auto c = row.removeFromLeft (w); labels[k].setBounds (c.removeFromTop (20)); knobs[k].setBounds (c); }
        view.setBounds (r);
    }
    bool isInterestedInFileDrag (const juce::StringArray& f) override { return f.size() == 1 && juce::File (f[0]).hasFileExtension ("pdb;ent"); }
    void filesDropped (const juce::StringArray& f, int, int) override { proc.loadFile (juce::File (f[0])); }
private:
    Processor& proc; juce::TextButton load { "Load..." }; std::unique_ptr<juce::FileChooser> chooser;
    using Combo = juce::AudioProcessorValueTreeState::ComboBoxAttachment; using Slide = juce::AudioProcessorValueTreeState::SliderAttachment;
    MoleculeView view; juce::MidiKeyboardComponent keys; juce::ComboBox method, molecule; juce::Label methodLabel, moleculeLabel;
    std::array<juce::Slider, 4> knobs; std::array<juce::Label, 4> labels;
    std::unique_ptr<Combo> methodLink; std::unique_ptr<juce::ParameterAttachment> moleculeLink; std::array<std::unique_ptr<Slide>, 4> links;
};

juce::AudioProcessorEditor* Processor::createEditor() { return new Editor (*this); }
juce::AudioProcessor* JUCE_CALLTYPE createPluginFilter() { return new Processor(); }
