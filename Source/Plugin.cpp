#include <JuceHeader.h>
#include "MoleculeView.h"
#include "Voicing.h"

static const juce::StringArray methodNames { "Resonators", "Mass-spring", "Waveguide" }, excitationNames { "Strike", "Noise", "Bow", "Blow" };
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
    { "Olanzapine", BinaryData::olanzapine_mol, "an antipsychotic medicine, every atom" },
    { "LSD", BinaryData::lsd_mol, "a psychedelic, every atom" },
    { "Serotonin", BinaryData::serotonin_mol, "a messenger in the brain, every atom" },
    { "HIV protease", BinaryData::hiv_protease_mol, "two matching halves, the target of many HIV drugs" },
    { "COVID spike tip", BinaryData::covid_spike_mol, "the part of the virus that grips our cells" },
    { "COVID envelope protein", BinaryData::covid_envelope_mol, "a ring of five spirals around a tiny pore" },
    { "Cyclodextrin", BinaryData::cyclodextrin_mol, "seven sugars joined in a ring" },
    { "Carbon ring", BinaryData::carbon_ring_mol, "60 carbon atoms in a loop" },
    { "Salt", BinaryData::salt_mol, "a crystal of sodium and chlorine" },
    { "Ice", BinaryData::ice_mol, "96 water molecules locked in place" },
    { "HIV capsid", BinaryData::hiv_capsid_mol, "the virus's shell: one point for each ring of proteins" },
    { "Mobius strip", BinaryData::mobius_mol, "a carbon ribbon with half a twist: one side, one edge" },
    { "Carbon doughnut", BinaryData::nanotorus_mol, "a carbon tube bent round to meet itself" },
    { "Zeolite", BinaryData::zeolite_mol, "a sponge of tiny cages, made of silicon and oxygen" },
    { "Dodecahedrane", BinaryData::dodecahedrane_mol, "twenty carbon atoms in a twelve-sided ball" },
    { "Chlorophyll", BinaryData::chlorophyll_mol, "what makes leaves green: a ring round magnesium, with a long tail" },
    { "Transfer RNA", BinaryData::trna_mol, "a strand folded into an L, which reads the genetic code" },
    { "Amyloid fibril", BinaryData::amyloid_mol, "five stacked strands, as found in Alzheimer's disease" } };
static const int loadedIndex = 9;
static const std::vector<std::pair<const char*, std::vector<int>>> menu {
    { "Carbon", { 0, 2, 1, 27, 3, 24, 25 } }, { "Crystals", { 7, 21, 22, 26 } }, { "Chains, rings and branches", { 4, 20, 19, 6 } }, { "Brain chemistry", { 15, 14, 13 } }, { "Proteins", { 10, 11, 5, 12, 30 } }, { "Viruses", { 23, 16, 17, 18 } }, { "DNA and RNA", { 8, 29 } }, { "Plants", { 28 } }, { "Your own", { 9 } } };
static juce::StringArray moleculeNames() { juce::StringArray n; for (auto& e : library) n.add (e.name); return n; }

// Every molecule as a pure shape (all atoms and bonds alike), and again with real masses and bond strengths.
static const std::vector<mol::Pair>& molecules()
{
    static const auto all = [] { std::vector<mol::Pair> v (library.size()); for (size_t k = 0; k < v.size(); ++k) if (auto* d = library[k].data) { v[k].shape.load (d, false); v[k].real.load (d, true); } return v; }();
    return all;
}

class Processor : public juce::AudioProcessor, private juce::Timer
{
public:
    Processor() : AudioProcessor (BusesProperties().withOutput ("Output", juce::AudioChannelSet::stereo())), state (*this, nullptr, "state", layout())
    {
        molecules();
        for (auto* id : { "method", "molecule", "strike", "listen", "decay", "damping", "hardness", "gain", "realAtoms", "listenRight", "stereo", "excitation", "fold", "sizeTuning", "width", "pull", "drift", "isotope", "temperature" }) raw[id] = state.getRawParameterValue (id);
        method = raw["method"]; molecule = raw["molecule"]; strike = raw["strike"]; listen = raw["listen"];
        decay = raw["decay"]; damping = raw["damping"]; hardness = raw["hardness"]; gain = raw["gain"]; realAtoms = raw["realAtoms"];
        listenRight = raw["listenRight"]; stereo = raw["stereo"]; excitation = raw["excitation"]; fold = raw["fold"]; sizeTuning = raw["sizeTuning"]; width = raw["width"]; pull = raw["pull"]; drift = raw["drift"]; isotope = raw["isotope"]; temperature = raw["temperature"]; startTimerHz (30);
    }
    static juce::AudioProcessorValueTreeState::ParameterLayout layout()
    {
        using F = juce::AudioParameterFloat; using C = juce::AudioParameterChoice; using R = juce::NormalisableRange<float>; using ID = juce::ParameterID;
        const auto v = mol::voicing (molecules()[5].real); // a new instrument starts with its first molecule's own voice
        R dec (0.05f, 10.f); dec.setSkewForCentre (1.0f);
        return { std::make_unique<C> (ID { "method", 1 }, "Method", methodNames, 0), std::make_unique<C> (ID { "molecule", 1 }, "Molecule", moleculeNames(), 5),
                 std::make_unique<F> (ID { "strike", 1 }, "Strike", R (0, 1), v.strike), std::make_unique<F> (ID { "listen", 1 }, "Listen", R (0, 1), v.listen),
                 std::make_unique<F> (ID { "decay", 1 }, "Decay", dec, v.decay), std::make_unique<F> (ID { "damping", 1 }, "Damping", R (0, 1), v.damping),
                 std::make_unique<F> (ID { "hardness", 1 }, "Hardness", R (0, 1), v.hardness), std::make_unique<F> (ID { "gain", 1 }, "Gain", R (-40, 6), 0.f),
                 std::make_unique<juce::AudioParameterBool> (ID { "realAtoms", 1 }, "Real atoms", true),
                 std::make_unique<F> (ID { "listenRight", 2 }, "Listen right", R (0, 1), v.listenRight), std::make_unique<juce::AudioParameterBool> (ID { "stereo", 2 }, "Stereo", true),
                 std::make_unique<C> (ID { "excitation", 2 }, "Excitation", excitationNames, 0), std::make_unique<F> (ID { "fold", 2 }, "Fold", R (0, 1), 1.f),
                 std::make_unique<juce::AudioParameterBool> (ID { "sizeTuning", 3 }, "Size tuning", false),
                 std::make_unique<F> (ID { "width", 4 }, "Strike width", R (0, 1), 0.f), std::make_unique<F> (ID { "pull", 4 }, "Harmonic pull", R (0, 1), 0.f), std::make_unique<F> (ID { "drift", 4 }, "Drift", R (0, 1), 0.f),
                 std::make_unique<F> (ID { "isotope", 5 }, "Isotope", R (0, 1), 0.f), std::make_unique<F> (ID { "temperature", 5 }, "Temperature", R (0, 1), 0.f) };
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
        auto* out = buffer.getWritePointer (0); auto* right = buffer.getNumChannels() > 1 ? buffer.getWritePointer (1) : nullptr; int pos = 0;
        auto run = [&] (int to) { synth.render (out + pos, right == nullptr ? nullptr : right + pos, to - pos); pos = to; };
        for (const auto m : midi)
        {
            const int at = juce::jlimit (pos, num, m.samplePosition); run (at);
            const auto msg = m.getMessage();
            if (msg.isNoteOn())
            {
                mol::Settings s; s.method = (int) method->load(); s.strike = strike->load(); s.listen = listen->load();
                s.decay = decay->load(); s.damping = damping->load(); s.hardness = hardness->load(); s.excitation = (int) excitation->load(); s.width = width->load(); s.pull = pull->load(); s.drift = drift->load(); s.temperature = temperature->load();
                s.listenRight = right != nullptr && stereo->load() > 0.5f ? listenRight->load() : -1.f;
                const auto* found = find ((int) molecule->load(), realAtoms->load() > 0.5f); if (found == nullptr) continue; // no file loaded yet
                const auto& m3 = *found;
                s.character = 1; if (sizeTuning->load() > 0.5f) s.octaves = mol::sizeOctaves (*findNatural ((int) molecule->load(), realAtoms->load() > 0.5f)); // by its natural weight, so that isotopes never move it an octave
                mol::Strike hit; hit.f0 = synth.noteOn (m3, s, msg.getNoteNumber(), msg.getFloatVelocity());
                hit.molecule = m3.id; hit.atom = m3.atomAt (s.strike); hit.velocity = msg.getFloatVelocity(); hit.settings = s; hit.note = msg.getNoteNumber();
                hit.seconds = juce::Time::getMillisecondCounterHiRes() * 0.001; strikes.push (hit);
            }
            else if (msg.isNoteOff()) synth.noteOff (msg.getNoteNumber());
            else if (msg.isSustainPedalOn() || msg.isSustainPedalOff()) synth.setPedal (msg.isSustainPedalOn());
            else if (msg.isAllNotesOff()) synth.releaseAll();
            else if (msg.isAllSoundOff()) synth.reset();
            tellPicture();
        }
        run (num); tellPicture();
        level.setTargetValue (juce::Decibels::decibelsToGain (gain->load()));
        for (int k = 0; k < num; ++k) { const float v = level.getNextValue(); out[k] = std::tanh (out[k] * v); if (right != nullptr) right[k] = std::tanh (right[k] * v); } // soft ceiling
        for (int c = 2; c < buffer.getNumChannels(); ++c) buffer.copyFrom (c, 0, buffer, 0, 0, num);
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
    void getStateInformation (juce::MemoryBlock& d) override { if (auto x = state.copyState().createXml()) { x->setAttribute ("voices", 1); /* marks sessions saved since molecules have had their own voices */ copyXmlToBinary (*x, d); } }
    void setStateInformation (const void* d, int n) override
    {
        if (auto x = getXmlFromBinary (d, n)) if (x->hasTagName (state.state.getType())) 
        {
            const bool beforeVoices = ! x->hasAttribute ("voices"); state.replaceState (juce::ValueTree::fromXml (*x)); mol::Structure s; const auto saved = state.state.getChildWithName ("loaded");
            if (saved.isValid() && unpack (saved["data"].toString(), s)) { s.note = saved["note"].toString().toStdString(); install (mol::build (s), saved["name"], s.note); } // under half a second, and ready before the first note
            else install (nullptr, {}, {});
            if (beforeVoices) applyVoice(); // saved before molecules had voices of their own
            if (const auto w = wantedFold(); w.base != nullptr) { auto f = mol::refold (*w.base, w.amount, w.isotope); const juce::ScopedLock gui (moleculeLock); useFolded (std::move (f), w.base->id, w.amount, w.isotope); } // ready before the first note
        }
    }

    //== Loading PDB files ==
    // Call while holding either the audio callback lock or moleculeLock.
    const mol::Molecule* find (int index, bool real) const
    {
        const auto* base = findNatural (index, real); return base != nullptr && folded != nullptr && foldedFrom == base->id && altered (*base) ? folded.get() : base;
    }
    bool altered (const mol::Molecule& m) const { return (m.folds() && fold->load() < 0.995f) || isotope->load() > 0.005f; }
    const mol::Molecule* findNatural (int index, bool real) const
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
                auto* p = self->state.getParameter ("molecule"); p->beginChangeGesture(); p->setValueNotifyingHost (p->convertTo0to1 ((float) loadedIndex)); p->endChangeGesture(); self->applyVoice();
                self->updateHostDisplay (juce::AudioProcessorListener::ChangeDetails().withNonParameterStateChanged (true));
            });
        });
    }
    bool canFold() const { const juce::ScopedLock sl (moleculeLock); const auto* m = findNatural ((int) molecule->load(), realAtoms->load() > 0.5f); return m != nullptr && m->folds(); }
    bool hasLoaded() const { return loaded != nullptr; }
    juce::String caption() const // shown under the molecule's name
    {
        if (busy) return "Working out the vibrations"; if (problem.isNotEmpty() && juce::Time::getMillisecondCounter() < problemUntil) return problem;
        const int k = (int) molecule->load(); if (k != loadedIndex) return library[(size_t) k].about;
        const juce::ScopedLock sl (moleculeLock); return loaded != nullptr ? loadedName + ": " + loadedNote : juce::String();
    }
    // Moves the strike and listening points, hardness, decay and damping to suit the chosen molecule. Call from the message thread, when the user picks one.
    void applyVoice()
    {
        mol::Voicing v;
        { const juce::ScopedLock sl (moleculeLock); const auto* m = findNatural ((int) molecule->load(), realAtoms->load() > 0.5f); if (m == nullptr) return; v = mol::voicing (*m); }
        for (auto [id, x] : std::initializer_list<std::pair<const char*, float>> { { "strike", v.strike }, { "listen", v.listen }, { "listenRight", v.listenRight }, { "hardness", v.hardness }, { "decay", v.decay }, { "damping", v.damping } })
        { auto* p = state.getParameter (id); p->beginChangeGesture(); p->setValueNotifyingHost (p->convertTo0to1 (x)); p->endChangeGesture(); }
    }
    juce::CriticalSection moleculeLock;
    juce::AudioProcessorValueTreeState state;
    juce::MidiKeyboardState keyboard;
    StrikeQueue strikes; // for the picture
private:
    void tellPicture() // about bowed notes that have ended
    {
        for (int k = 0; k < synth.numEnded; ++k) { mol::Strike e; e.ends = true; e.note = synth.ended[(size_t) k]; e.seconds = juce::Time::getMillisecondCounterHiRes() * 0.001; strikes.push (e); } synth.numEnded = 0;
    }
    //== Folding and isotopes == The vibrations are solved again in the background whenever a knob or the molecule changes. Notes already ringing are left alone.
    struct Wanted { const mol::Molecule* base = nullptr; float amount = 1, isotope = 0; };
    Wanted wantedFold() const
    {
        const float heavy = std::round (isotope->load() * 100) / 100; const auto* base = findNatural ((int) molecule->load(), realAtoms->load() > 0.5f);
        if (base == nullptr || ! altered (*base)) return {}; const float amount = base->folds() ? std::round (fold->load() * 100) / 100 : 1.f;
        return folded != nullptr && foldedFrom == base->id && std::abs (foldedBy - amount) < 0.001f && std::abs (heavyBy - heavy) < 0.001f ? Wanted() : Wanted { base, amount, heavy };
    }
    void useFolded (std::unique_ptr<mol::Molecule> next, uint64_t from, float amount, float heavy) // call while holding moleculeLock
    {
        const juce::ScopedLock audio (getCallbackLock()); std::swap (folded, next); foldedFrom = from; foldedBy = amount; heavyBy = heavy; if (next != nullptr) retired.push_back (std::move (next));
    }
    void timerCallback() override
    {
        const juce::ScopedLock gui (moleculeLock); std::vector<std::unique_ptr<mol::Molecule>> done; // freed after the audio lock is released
        if (! retired.empty()) { const juce::ScopedLock audio (getCallbackLock()); for (auto& m : retired) if (! synth.uses (m.get())) done.push_back (std::move (m)); retired.erase (std::remove (retired.begin(), retired.end(), nullptr), retired.end()); }
        const auto w = wantedFold(); if (folding || w.base == nullptr) return;
        folding = true; juce::WeakReference<Processor> self (this); auto base = std::make_shared<mol::Molecule> (*w.base); // a copy, as a loaded molecule may be replaced meanwhile
        pool.addJob ([self, base, amount = w.amount, heavy = w.isotope]
        {
            auto result = std::make_shared<std::unique_ptr<mol::Molecule>> (mol::refold (*base, amount, heavy));
            juce::MessageManager::callAsync ([self, result, from = base->id, amount, heavy] { if (self == nullptr) return; self->folding = false; const juce::ScopedLock sl (self->moleculeLock); self->useFolded (std::move (*result), from, amount, heavy); });
        });
    }
    std::unique_ptr<mol::Molecule> folded; uint64_t foldedFrom = 0; float foldedBy = 1, heavyBy = 0; bool folding = false; std::vector<std::unique_ptr<mol::Molecule>> retired;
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
    std::atomic<float> *method, *molecule, *strike, *listen, *decay, *damping, *hardness, *gain, *realAtoms, *listenRight, *stereo, *excitation, *fold, *sizeTuning, *width, *pull, *drift, *isotope, *temperature;
    juce::SmoothedValue<float> level;
    mol::Synth synth;
    juce::ThreadPool pool { 1 }; // last, so that it stops first
    JUCE_DECLARE_WEAK_REFERENCEABLE (Processor)
};

class Editor : public juce::AudioProcessorEditor, public juce::FileDragAndDropTarget, private juce::Timer
{
public:
    Editor (Processor& p) : AudioProcessorEditor (p), proc (p), view (p.state, p.strikes, [&p] (int k, bool real) { return p.find (k, real); }, p.moleculeLock), keys (p.keyboard, juce::MidiKeyboardComponent::horizontalKeyboard),
        method (*p.state.getParameter ("method"), methodNames, look::text), excitation (*p.state.getParameter ("excitation"), excitationNames, look::excite)
    {
        setLookAndFeel (&style);
        for (auto& [heading, items] : menu) { molecule.addSectionHeading (heading); for (int k : items) molecule.addItem (library[(size_t) k].name, k + 1); }
        for (auto* c : std::initializer_list<juce::Component*> { &view, &molecule, &caption, &back, &next, &load, &method, &excitation, &real, &sizes, &stereo, &keys }) addAndMakeVisible (c);
        load.onClick = [this]
        {
            chooser = std::make_unique<juce::FileChooser> ("Choose a PDB file", juce::File(), "*.pdb;*.ent");
            chooser->launchAsync (juce::FileBrowserComponent::openMode | juce::FileBrowserComponent::canSelectFiles, [this] (const juce::FileChooser& c) { if (c.getResult() != juce::File()) proc.loadFile (c.getResult()); });
        };
        // linked by item number, not position, as the menu is in its own order
        moleculeLink = std::make_unique<juce::ParameterAttachment> (*p.state.getParameter ("molecule"), [this] (float v) { molecule.setSelectedId (juce::roundToInt (v) + 1, juce::dontSendNotification); });
        molecule.onChange = [this] { if (const int id = molecule.getSelectedId(); id > 0) { moleculeLink->setValueAsCompleteGesture ((float) (id - 1)); proc.applyVoice(); } }; moleculeLink->sendInitialUpdate();
        molecule.setComponentID ("moleculeMenu"); back.onClick = [this] { step (-1); }; next.onClick = [this] { step (1); }; back.setTooltip ("Previous molecule"); next.setTooltip ("Next molecule");
        caption.setFont (look::font (14)); caption.setBorderSize ({ 0, 0, 0, 0 }); caption.setMinimumHorizontalScale (0.8f);
        realLink = std::make_unique<Button> (p.state, "realAtoms", real); stereoLink = std::make_unique<Button> (p.state, "stereo", stereo); sizeLink = std::make_unique<Button> (p.state, "sizeTuning", sizes); sizes.setColour (juce::ToggleButton::tickColourId, look::molecule); sizes.setTooltip ("Big molecules play lower and small ones higher, in whole octaves."); real.setColour (juce::ToggleButton::tickColourId, look::molecule); stereo.setColour (juce::ToggleButton::tickColourId, look::listen);
        real.setTooltip ("On: real atomic weights and bond strengths. Off: only the shape counts."); stereo.setTooltip ("Listen at two atoms, L and R. Drag their rings to move them.");
        method.setTooltips ({ "The molecule's vibrations, worked out in advance", "Atoms as weights, bonds as springs", "Bonds as tubes tuned to the note: harmonic, with the molecule shimmering round it" });
        excitation.setTooltips ({ "One hit", "A short burst of noise", "Keeps sounding while the key is held", "A breath of air, for as long as the key is held. Hardness takes it from soft to forced" });
        struct Knob { const char *id, *name, *tip; juce::Colour colour; };
        const Knob all[] { { "hardness", "Hardness", "Soft and dull to hard and bright", look::excite }, { "fold", "Fold", "Loosens the links that hold a protein or DNA in shape", look::molecule }, { "decay", "Decay", "How long the lowest vibration rings", look::ringing },
                           { "damping", "Damping", "How much sooner high overtones die away", look::ringing }, { "gain", "Volume", "", look::listen },
                           { "width", "Width", "From a sharp tap on one atom to a broad mallet that pushes a whole region", look::excite }, { "pull", "Harmonic", "Pulls the overtones onto true harmonics, so that chords blend", look::ringing },
                           { "drift", "Drift", "The listening points swap places and back as each note rings, walking along the bonds. Higher is faster.", look::listen },
                           { "isotope", "Isotope", "Swaps a scattering of atoms for heavier isotopes, which shifts the overtones. Beyond 50% they are heavier than any real ones.", look::molecule },
                           { "temperature", "Temperature", "Heat makes every overtone wander in pitch and notes fade sooner", look::molecule } };
        for (size_t k = 0; k < knobs.size(); ++k)
        {
            auto& s = knobs[k]; addAndMakeVisible (s); /* first, so that it takes on the style */ s.setSliderStyle (juce::Slider::RotaryHorizontalVerticalDrag); s.setTextBoxStyle (juce::Slider::TextBoxBelow, false, 72, 18); s.setColour (juce::Slider::rotarySliderFillColourId, all[k].colour); s.setTooltip (all[k].tip);
            links[k] = std::make_unique<Slide> (p.state, all[k].id, s); const bool percent = k < 2 || k == 3 || k > 4; if (auto* q = p.state.getParameter (all[k].id)) s.setDoubleClickReturnValue (true, q->convertFrom0to1 (q->getDefaultValue()));
            s.textFromValueFunction = [k, percent] (double x) { return percent ? juce::String (juce::roundToInt (x * 100)) + "%" : k == 2 ? juce::String (x, x < 1 ? 2 : 1) + " s" : juce::String (std::abs (x) < 0.05 ? 0.0 : x, 1) + " dB"; };
            s.valueFromTextFunction = [percent] (const juce::String& t) { return t.getDoubleValue() / (percent ? 100 : 1); }; s.updateText();
            labels[k].setText (all[k].name, juce::dontSendNotification); labels[k].setFont (look::font (14)); labels[k].setJustificationType (juce::Justification::centred); labels[k].setBorderSize ({ 0, 0, 0, 0 }); addAndMakeVisible (labels[k]);
        }
        knobs[1].setComponentID ("foldKnob");
        using K = juce::MidiKeyboardComponent; keys.setColour (K::whiteNoteColourId, juce::Colour (0xffc9d0d7)); keys.setColour (K::blackNoteColourId, juce::Colour (0xff232a31)); keys.setColour (K::keySeparatorLineColourId, look::ink); keys.setColour (K::shadowColourId, juce::Colours::transparentBlack);
        keys.setColour (K::keyDownOverlayColourId, look::excite); keys.setColour (K::mouseOverKeyOverlayColourId, look::excite.withAlpha (0.35f)); keys.setColour (K::textLabelColourId, juce::Colour (0xff4a545e)); keys.setAvailableRange (24, 96); keys.setScrollButtonsVisible (false);
        timerCallback(); startTimerHz (12); setResizable (true, true); setResizeLimits (1240, 600, 1900, 1400); setSize (1280, 780);
    }
    ~Editor() override { setLookAndFeel (nullptr); }
    void paint (juce::Graphics& g) override
    {
        g.fillAll (look::ink); g.setColour (look::panel); g.fillRect (panel); g.setColour (look::line); g.fillRect (panel.withHeight (1));
        if (logo != nullptr) logo->drawWithin (g, juce::Rectangle<int> (getWidth() - 16 - 100, 51, 100, 17).toFloat(), juce::RectanglePlacement::xRight, 0.55f);
        const char* names[] { "Excite", "Molecule", "Ring", "Listen" }; const juce::Colour colours[] { look::excite, look::molecule, look::ringing, look::listen };
        for (size_t k = 0; k < 4; ++k)
        {
            g.setFont (look::font (15, true)); g.setColour (colours[k]); g.drawText (names[k], groups[k].withHeight (20), juce::Justification::centredLeft);
            if (k > 0) { g.setColour (look::line); g.fillRect (groups[k].getX() - 16, panel.getY() + 14, 1, panel.getHeight() - 28); }
        }
    }
    void resized() override
    {
        auto r = getLocalBounds(); keys.setBounds (r.removeFromBottom (72)); keys.setKeyWidth ((float) getWidth() / 43.f); panel = r.removeFromBottom (142);
        auto top = r.removeFromTop (70).reduced (16, 0).withTrimmedTop (12); method.setBounds (top.removeFromRight (310).withHeight (32)); top.removeFromRight (12); load.setBounds (top.removeFromRight (78).withHeight (32));
        next.setBounds (top.removeFromRight (30).withHeight (32)); back.setBounds (top.removeFromRight (30).withHeight (32)); top.removeFromRight (8); molecule.setBounds (top.removeFromTop (34)); caption.setBounds (top.removeFromTop (20)); view.setBounds (r);
        auto p = panel.reduced (16, 12); const float share[] { 0.285f, 0.29f, 0.235f, 0.19f }; const int w = p.getWidth(); for (size_t k = 0; k < 4; ++k) { auto g = p.removeFromLeft (juce::roundToInt ((float) w * share[k])); if (k > 0) g.removeFromLeft (16); if (k < 3) g.removeFromRight (16); groups[k] = g; }
        auto knob = [this] (size_t k, juce::Rectangle<int> a) { labels[k].setBounds (a.removeFromTop (20)); knobs[k].setBounds (a); }; auto g = groups;
        knob (5, g[0].removeFromRight (72)); knob (0, g[0].removeFromRight (72)); g[0].removeFromTop (44); excitation.setBounds (g[0].removeFromTop (32).withTrimmedRight (8));
        knob (9, g[1].removeFromRight (72)); knob (8, g[1].removeFromRight (72)); knob (1, g[1].removeFromRight (72)); g[1].removeFromTop (34); real.setBounds (g[1].removeFromTop (24)); g[1].removeFromTop (6); sizes.setBounds (g[1].removeFromTop (24));
        g[2].removeFromLeft (36); knob (2, g[2].removeFromLeft (g[2].getWidth() / 3)); knob (3, g[2].removeFromLeft (g[2].getWidth() / 2)); knob (6, g[2]);
        knob (4, g[3].removeFromRight (72)); knob (7, g[3].removeFromRight (72)); g[3].removeFromTop (48); stereo.setBounds (g[3].removeFromTop (24));
    }
    bool isInterestedInFileDrag (const juce::StringArray& f) override { return f.size() == 1 && juce::File (f[0]).hasFileExtension ("pdb;ent"); }
    void filesDropped (const juce::StringArray& f, int, int) override { proc.loadFile (juce::File (f[0])); }
private:
    void timerCallback() override
    {
        caption.setText (proc.caption(), juce::dontSendNotification);
        if (const bool can = proc.canFold(); can != knobs[1].isEnabled() || ! started) { started = true; knobs[1].setEnabled (can); labels[1].setAlpha (can ? 1.f : 0.4f); knobs[1].setTooltip (can ? "Loosens the links that hold a protein or DNA in shape" : "This molecule has no links to loosen"); }
    }
    void step (int by) // through the menu, in the order shown
    {
        std::vector<int> order; for (auto& [heading, items] : menu) for (int k : items) if (k != loadedIndex || proc.hasLoaded()) order.push_back (k + 1);
        const auto at = std::find (order.begin(), order.end(), molecule.getSelectedId()); const int n = (int) order.size(), here = at == order.end() ? 0 : (int) (at - order.begin()); molecule.setSelectedId (order[(size_t) ((here + by + n) % n)], juce::sendNotificationSync);
    }
    look::Style style; Processor& proc; std::unique_ptr<juce::FileChooser> chooser; juce::TooltipWindow tips { this, 600 };
    using Slide = juce::AudioProcessorValueTreeState::SliderAttachment; using Button = juce::AudioProcessorValueTreeState::ButtonAttachment;
    std::unique_ptr<juce::Drawable> logo = juce::Drawable::createFromImageData (BinaryData::micalabwhite_svg, BinaryData::micalabwhite_svgSize); // Mica Lab
    MoleculeView view; look::Keys keys; juce::ComboBox molecule; look::Choice method, excitation; juce::Label caption; juce::TextButton load { "Load file" }, back { "<" }, next { ">" }; juce::ToggleButton real { "Real atoms" }, sizes { "Size tuning" }, stereo { "Stereo" };
    std::array<juce::Slider, 10> knobs; std::array<juce::Label, 10> labels; std::array<juce::Rectangle<int>, 4> groups; juce::Rectangle<int> panel; bool started = false;
    std::unique_ptr<juce::ParameterAttachment> moleculeLink; std::unique_ptr<Button> realLink, stereoLink, sizeLink; std::array<std::unique_ptr<Slide>, 10> links;
};

juce::AudioProcessorEditor* Processor::createEditor() { return new Editor (*this); }
juce::AudioProcessor* JUCE_CALLTYPE createPluginFilter() { return new Processor(); }
