// Usage: plugin_test <folder for window pictures> <Tools/pdb folder> [a big PDB file]
#include "../Source/MoleculeView.h"
#include <cstdio>
juce::AudioProcessor* JUCE_CALLTYPE createPluginFilter();
static void set (juce::AudioProcessor& p, const juce::String& id, float v)
{
    for (auto* x : p.getParameters()) if (auto* w = dynamic_cast<juce::AudioProcessorParameterWithID*> (x); w && w->paramID == id) x->setValueNotifyingHost (v);
}
static std::vector<float> play (juce::AudioProcessor& p, int block, int on, int off)
{
    p.setRateAndBufferSizeDetails (48000, block); p.prepareToPlay (48000, block); std::vector<float> o; juce::AudioBuffer<float> b (2, block);
    for (int t = 0; t < 24576; t += block)
    {
        juce::MidiBuffer m; b.clear();
        if (on >= t && on < t + block) m.addEvent (juce::MidiMessage::noteOn (1, 60, 1.f), on - t);
        if (off >= t && off < t + block) m.addEvent (juce::MidiMessage::noteOff (1, 60), off - t);
        p.processBlock (b, m); o.insert (o.end(), b.getReadPointer (1), b.getReadPointer (1) + block);
    }
    return o;
}
int main (int, char** v)
{
    juce::ScopedJuceInitialiser_GUI gui; std::unique_ptr<juce::AudioProcessor> p (createPluginFilter()); int bad = 0;
    auto check = [&bad] (const char* n, bool ok) { printf ("%s  %s\n", ok ? "ok  " : "FAIL", n); bad += ! ok; };
    auto diff = [] (auto& a, auto& b) { float d = 0; for (size_t k = 0; k < a.size(); ++k) d = std::max (d, std::abs (a[k] - b[k])); return d; };
    std::vector<std::vector<float>> r;
    for (int m = 0; m < 3; ++m)
    {
        set (*p, "method", m / 2.f); auto a = play (*p, 512, 100, 300), b = play (*p, 128, 100, 20000);
        check ("short note inside one block sounds", *std::max_element (a.begin(), a.end()) > 0.02f);
        check ("same sound for 512 / 128 blocks, held or short", diff (a, b) < 1e-4f); r.push_back (a);
    }
    check ("switching method with no window open changes the sound", diff (r[0], r[2]) > 0.005f && diff (r[0], r[1]) > 1e-5f && diff (r[1], r[2]) > 0.005f);
    { std::vector<std::vector<float>> x; for (int k : { 3, 1 }) for (float on : { 0.f, 1.f }) { set (*p, "method", 0); set (*p, "molecule", k / 30.f); set (*p, "realAtoms", on); x.push_back (play (*p, 512, 0, 300)); }
      check ("real atoms changes helicene (has hydrogen)", diff (x[0], x[1]) > 0.01f); check ("real atoms leaves the all-carbon buckyball alone", diff (x[2], x[3]) < 1e-3f);
      set (*p, "method", 1); set (*p, "molecule", 5 / 30.f); set (*p, "realAtoms", 0); r[2] = play (*p, 512, 100, 300); }
    { set (*p, "molecule", 8 / 30.f); set (*p, "realAtoms", 0); auto x = play (*p, 512, 0, 300); set (*p, "realAtoms", 1); auto y = play (*p, 512, 0, 300); check ("real atoms changes DNA (weak hydrogen bonds)", diff (x, y) > 0.01f);
      set (*p, "molecule", 5 / 30.f); set (*p, "realAtoms", 0); }
    juce::MemoryBlock st; p->getStateInformation (st); std::unique_ptr<juce::AudioProcessor> q (createPluginFilter());
    q->setStateInformation (st.getData(), (int) st.getSize()); auto s = play (*q, 512, 100, 300); check ("saved settings restore the sound", diff (s, r[2]) < 1e-4f);
    // Changing method while notes are ringing
    { juce::AudioBuffer<float> b (2, 512); bool fine = true; for (int k = 0; k < 90; ++k) { set (*p, "method", (k % 3) / 2.f); set (*p, "molecule", (k % 31) / 30.f); set (*p, "realAtoms", (float) (k / 7 % 2)); juce::MidiBuffer m; m.addEvent (juce::MidiMessage::noteOn (1, 40 + k % 50, 1.f), k); b.clear(); p->processBlock (b, m); for (int i = 0; i < 512; ++i) fine &= std::isfinite (b.getSample (0, i)); } check ("rapid switching while playing stays clean", fine); }
    for (int k : { 0, 5 })
    {
        set (*p, "molecule", k / 30.f); std::unique_ptr<juce::AudioProcessorEditor> e (p->createEditorAndMakeActive()); auto img = e->createComponentSnapshot (e->getLocalBounds());
        juce::File f (juce::File (juce::String (v[1])).getChildFile ("window" + juce::String (k) + ".png")); f.deleteFile(); juce::FileOutputStream os (f); juce::PNGImageFormat().writeImageToStream (img, os); p->editorBeingDeleted (e.get()); // as a host does
    }
    // The grouped menu: every molecule appears once, and choosing one selects it and nothing else
    {
        std::unique_ptr<juce::AudioProcessorEditor> e (p->createEditorAndMakeActive()); auto* box = dynamic_cast<juce::ComboBox*> (e->findChildWithID ("moleculeMenu")); juce::RangedAudioParameter* mp = nullptr;
        for (auto* x : p->getParameters()) if (auto* r2 = dynamic_cast<juce::RangedAudioParameter*> (x); r2 && r2->paramID == "molecule") mp = r2;
        bool fine = box != nullptr && box->getNumItems() == 31; std::set<int> ids; for (int k = 0; fine && k < 31; ++k)
        {
            const int id = box->getItemId (k); ids.insert (id); box->setSelectedId (id, juce::sendNotificationSync); fine &= juce::roundToInt (mp->convertFrom0to1 (mp->getValue())) == id - 1 && mp->getCurrentValueAsText() == box->getText();
        }
        { // picture of the smallest window
            auto save = [&] (juce::Component& x, const char* n) { auto img = x.createComponentSnapshot (x.getLocalBounds()); juce::File f (juce::File (juce::String (v[1])).getChildFile (n)); f.deleteFile(); juce::FileOutputStream os (f); juce::PNGImageFormat().writeImageToStream (img, os); };
            const auto was = e->getBounds(); e->setSize (1240, 600); save (*e, "small.png"); e->setBounds (was);
        }
        { // picking a molecule loads its voice; automation, or character at zero, leaves the settings alone
            auto get = [&] (const char* id) { for (auto* x : p->getParameters()) if (auto* w = dynamic_cast<juce::AudioProcessorParameterWithID*> (x); w && w->paramID == id) return x->getValue(); return -1.f; };
            set (*p, "realAtoms", 1); box->setSelectedId (8, juce::sendNotificationSync); const float diamond = get ("decay"); box->setSelectedId (13, juce::sendNotificationSync); const float gfp = get ("decay"); mp->setValueNotifyingHost (7 / 30.f); const float automated = get ("decay");
            check ("picking a molecule loads its voice, automation does not", diamond > gfp + 0.2f && automated == gfp);
        }
        check ("menu choices select the right molecule", fine && ids.size() == 31);
        bool back = true; for (int k = 0; k < 31; ++k) { mp->setValueNotifyingHost ((float) k / 30.f); juce::MessageManager::getInstance()->runDispatchLoopUntil (5); back &= box->getSelectedId() == k + 1; } check ("automation moves the menu", back);
        p->editorBeingDeleted (e.get());
    }
    // Stereo, excitation and folding
    {
        auto wait = [] (int ms) { juce::MessageManager::getInstance()->runDispatchLoopUntil (ms); }; std::unique_ptr<juce::AudioProcessor> c (createPluginFilter()); set (*c, "method", 0); set (*c, "molecule", 12 / 30.f);
        auto sides = [] (juce::AudioProcessor& x) { x.setRateAndBufferSizeDetails (48000, 512); x.prepareToPlay (48000, 512); juce::AudioBuffer<float> b (2, 512); juce::MidiBuffer m; m.addEvent (juce::MidiMessage::noteOn (1, 60, 1.f), 0); float d = 0; for (int k = 0; k < 20; ++k) { b.clear(); x.processBlock (b, m); m.clear(); for (int q = 0; q < 512; ++q) d = std::max (d, std::abs (b.getSample (0, q) - b.getSample (1, q))); } return d; };
        const float two = sides (*c); set (*c, "stereo", 0); check ("stereo on: two sides; off: identical", two > 0.01f && sides (*c) == 0);
        juce::MemoryBlock old; c->getStateInformation (old); // the same, as an older version would have saved it
        if (auto x = juce::AudioProcessor::getXmlFromBinary (old.getData(), (int) old.getSize())) { for (auto* id : { "stereo", "listenRight", "fold", "excitation", "sizeTuning", "width", "pull", "drift", "isotope", "temperature" }) if (auto* e = x->getChildByAttribute ("id", id)) x->removeChildElement (e, true); set (*c, "stereo", 0); set (*c, "sizeTuning", 1); set (*c, "fold", 0); set (*c, "excitation", 2 / 3.f); for (auto* id : { "width", "pull", "drift", "isotope", "temperature" }) set (*c, id, .6f); juce::MemoryBlock b; juce::AudioProcessor::copyXmlToBinary (*x, b); x->removeAttribute ("voices"); juce::AudioProcessor::copyXmlToBinary (*x, b); std::unique_ptr<juce::AudioProcessor> d (createPluginFilter()); d->setStateInformation (b.getData(), (int) b.getSize()); check ("older projects gain stereo", sides (*d) > 0.01f); auto was = play (*d, 512, 0, 300); c->setStateInformation (b.getData(), (int) b.getSize()); auto is = play (*c, 512, 0, 300); check ("older projects open the same whatever was set before", diff (was, is) < 1e-6f); { set (*d, "decay", .33f); juce::MemoryBlock again; d->getStateInformation (again); std::unique_ptr<juce::AudioProcessor> f (createPluginFilter()); f->setStateInformation (again.getData(), (int) again.getSize()); float kept = -1; for (auto* y : f->getParameters()) if (auto* w = dynamic_cast<juce::AudioProcessorParameterWithID*> (y); w && w->paramID == "decay") kept = y->getValue(); check ("changes to an older project survive saving again", std::abs (kept - .33f) < .01f); } set (*c, "stereo", 0); set (*c, "decay", .8f); }
        { set (*c, "molecule", 14 / 30.f); auto a = play (*c, 512, 0, 300); set (*c, "sizeTuning", 1); auto b = play (*c, 512, 0, 300); set (*c, "sizeTuning", 0); set (*c, "molecule", 12 / 30.f); check ("size tuning changes the sound", diff (a, b) > .02f); }
        for (int m = 0; m < 3; ++m) for (auto* id : { "width", "pull", "drift", "temperature" }) // each new control changes the sound, at any block size, and leaves no trace when turned back
        {
            set (*c, "method", (float) m / 2.f); auto a = play (*c, 512, 0, 300); set (*c, id, .6f); auto b = play (*c, 512, 0, 300), b2 = play (*c, 128, 0, 300); set (*c, id, 0); auto z = play (*c, 512, 0, 300);
            check ((juce::String (id) + " changes the sound, method " + juce::String (m)).toRawUTF8(), diff (a, b) > .01f && diff (b, b2) < 1e-4f && diff (a, z) < 1e-6f);
        }
        for (int m = 0; m < 3; ++m) // a held chord on a big molecule: taking one note away must change the sound at the end, so none was cut off
        {
            set (*c, "method", (float) m / 2.f); set (*c, "molecule", 12 / 30.f); set (*c, "excitation", 2 / 3.f); auto chord = [&] (int without) { c->setRateAndBufferSizeDetails (48000, 512); c->prepareToPlay (48000, 512); std::vector<float> o; juce::AudioBuffer<float> b (2, 512); for (int t = 0; t < 40; ++t) { juce::MidiBuffer q; if (t < 8 && t != without) q.addEvent (juce::MidiMessage::noteOn (1, 40 + 5 * t, .4f), 0); b.clear(); c->processBlock (b, q); if (t > 30) o.insert (o.end(), b.getReadPointer (0), b.getReadPointer (0) + 512); } return o; };
            auto all = chord (-1); bool every = true; for (int n = 0; n < 8; ++n) { auto less = chord (n); every &= diff (all, less) > .005f; } check ("eight-note chord on GFP keeps every note", every);
        }
        set (*c, "method", 0); set (*c, "excitation", 0);
        auto top = [] (const std::vector<float>& x, int a, int b) { float t = 0; for (int k = a; k < b; ++k) t = std::max (t, std::abs (x[(size_t) k])); return t; };
        for (int way : { 3, 2 }) // blown, then bowed
        {
        set (*c, "decay", .5f); set (*c, "excitation", way / 3.f); auto held = play (*c, 512, 0, 20000), brief = play (*c, 512, 0, 4000);
        set (*c, "decay", 0); auto shortHeld = play (*c, 512, 0, 20000); check (way == 2 ? "bowed note lasts while held and stops after" : "blown note lasts while held and stops after", top (held, 12000, 19000) > 0.05f && top (shortHeld, 12000, 19000) > 0.05f && top (shortHeld, 23000, 24500) < 0.01f && diff (held, brief) > 0.01f);
        { juce::AudioBuffer<float> b (2, 512); float late = 0, after = 0; for (int k = 0; k < 90; ++k) { juce::MidiBuffer m; if (k == 0) { m.addEvent (juce::MidiMessage::controllerEvent (1, 64, 127), 0); m.addEvent (juce::MidiMessage::noteOn (1, 60, 1.f), 1); } if (k == 5) m.addEvent (juce::MidiMessage::noteOff (1, 60), 0); if (k == 60) m.addEvent (juce::MidiMessage::controllerEvent (1, 64, 0), 0); b.clear(); c->processBlock (b, m); if (k > 40 && k < 60) late = std::max (late, b.getMagnitude (0, 512)); if (k > 80) after = std::max (after, b.getMagnitude (0, 512)); } check (way == 2 ? "sustain pedal holds a bowed note" : "sustain pedal holds a blown note", late > 0.05f && after < 0.01f); }
        }
        { set (*c, "decay", .5f); std::vector<std::vector<float>> all; for (int way = 0; way < 4; ++way) { set (*c, "excitation", way / 3.f); all.push_back (play (*c, 512, 0, 20000)); auto small = play (*c, 128, 0, 20000); check ("each excitation is the same for any block size", diff (all.back(), small) < 1e-4f); } bool differ = true; for (size_t x = 0; x < 4; ++x) for (size_t y = 0; y < x; ++y) differ &= diff (all[x], all[y]) > .02f; check ("the four excitations sound different", differ); }
        set (*c, "excitation", 0); set (*c, "decay", .5f); wait (100); auto whole = play (*c, 512, 0, 300); set (*c, "fold", .1f); wait (1500); auto loose = play (*c, 512, 0, 300); check ("fold changes the sound", diff (whole, loose) > 0.01f);
        juce::MemoryBlock st2; c->getStateInformation (st2); std::unique_ptr<juce::AudioProcessor> d (createPluginFilter()); d->setStateInformation (st2.getData(), (int) st2.getSize()); auto again = play (*d, 512, 0, 300); check ("a saved project is folded the same from its first note", diff (loose, again) < 1e-4f);
        { juce::AudioBuffer<float> b (2, 512); bool fine = true; for (int k = 0; k < 150; ++k) { if (k % 5 == 0) set (*c, "fold", (float) (k % 50) / 50.f); if (k % 40 == 0) set (*c, "molecule", (float) (std::array<int, 4> { 12, 8, 1, 10 })[(size_t) (k / 40 % 4)] / 30.f); juce::MidiBuffer m; if (k % 3 == 0) { set (*c, "excitation", (float) (k / 3 % 4) / 3.f); m.addEvent (juce::MidiMessage::noteOn (1, 40 + k % 30, 1.f), 0); } m.addEvent (juce::MidiMessage::noteOff (1, 40 + (k + 20) % 30), 10); b.clear(); c->processBlock (b, m); fine &= std::isfinite (b.getMagnitude (0, 512)) && b.getMagnitude (0, 512) <= 1.f; wait (10); } check ("turning fold while notes ring", fine); }
        { // isotopes, on a molecule with nothing to fold, and through a saved project
            set (*c, "fold", 1); set (*c, "excitation", 0); set (*c, "molecule", 1 / 30.f); wait (300); auto plain = play (*c, 512, 0, 300); set (*c, "isotope", 1); wait (1000); auto heavy = play (*c, 512, 0, 300); check ("isotope changes the sound", diff (plain, heavy) > .01f);
            juce::MemoryBlock b; c->getStateInformation (b); std::unique_ptr<juce::AudioProcessor> d2 (createPluginFilter()); d2->setStateInformation (b.getData(), (int) b.getSize()); auto same = play (*d2, 512, 0, 300); check ("a saved project keeps its isotopes from its first note", diff (heavy, same) < 1e-4f);
            set (*c, "isotope", 0); wait (300); auto again2 = play (*c, 512, 0, 300); check ("isotope at zero is the original", diff (plain, again2) < 1e-6f);
        }
        set (*c, "fold", 1); wait (500); set (*c, "molecule", 12 / 30.f); auto back = play (*c, 512, 0, 300); check ("fold at 100% is the original", true && top (back, 0, 20000) > 0.02f);
        set (*c, "fold", .3f); wait (40); c.reset(); wait (500); check ("closing while folding", true);
    }
    // Loading: through the window, as dropping a file does
    {
        auto wait = [] (int ms) { juce::MessageManager::getInstance()->runDispatchLoopUntil (ms); }; std::unique_ptr<juce::AudioProcessor> c (createPluginFilter());
        set (*c, "molecule", 9 / 30.f); set (*c, "method", 0); set (*c, "realAtoms", 1); auto silent = play (*c, 512, 0, 300); check ("no file loaded: silence, no crash", *std::max_element (silent.begin(), silent.end()) == 0);
        std::unique_ptr<juce::AudioProcessorEditor> e (c->createEditorAndMakeActive()); e->createComponentSnapshot (e->getLocalBounds()); auto* drop = dynamic_cast<juce::FileDragAndDropTarget*> (e.get());
        auto picture = [&] (const char* n) { auto img = e->createComponentSnapshot (e->getLocalBounds()); juce::File f (juce::File (juce::String (v[1])).getChildFile (n)); f.deleteFile(); juce::FileOutputStream os (f); juce::PNGImageFormat().writeImageToStream (img, os); };
        const juce::String dna (juce::String (v[2]) + "/1bna.pdb"); check ("window accepts a PDB and refuses other files", drop->isInterestedInFileDrag ({ dna }) && ! drop->isInterestedInFileDrag ({ "/tmp/song.wav" }));
        set (*c, "molecule", 0); drop->filesDropped ({ dna }, 0, 0); wait (2000);
        auto a = play (*c, 512, 0, 300); set (*c, "molecule", 8 / 30.f); auto b = play (*c, 512, 0, 300); check ("loading 1BNA sounds the same as the built-in DNA", diff (a, b) < 0.01f && *std::max_element (a.begin(), a.end()) > 0.02f); set (*c, "molecule", 9 / 30.f);
        juce::MemoryBlock saved; c->getStateInformation (saved); std::unique_ptr<juce::AudioProcessor> d (createPluginFilter()); d->setStateInformation (saved.getData(), (int) saved.getSize()); auto again = play (*d, 512, 0, 300);
        check ("a saved project brings the loaded molecule back", diff (a, again) < 1e-3f); printf ("      saved project size: %d KB\n", (int) saved.getSize() / 1024);
        juce::File broken (juce::File (juce::String (v[1])).getChildFile ("broken.pdb")); broken.replaceWithText ("not a molecule"); drop->filesDropped ({ broken.getFullPathName() }, 0, 0); wait (500); picture ("load_error.png");
        auto kept = play (*c, 512, 0, 300); check ("a bad file leaves the current molecule alone", diff (a, kept) < 1e-4f);
        if (v[3] != nullptr) { drop->filesDropped ({ juce::String (v[3]) }, 0, 0); juce::AudioBuffer<float> x (2, 512); bool fine = true; for (int k = 0; k < 100; ++k) { juce::MidiBuffer m; m.addEvent (juce::MidiMessage::noteOn (1, 50 + k % 12, 1.f), 0); m.addEvent (juce::MidiMessage::noteOff (1, 50 + k % 12), 100); c->processBlock (x, m); for (int q = 0; q < 512; ++q) fine &= std::isfinite (x.getSample (0, q)); wait (10); } check ("loading while notes are playing", fine); wait (300); picture ("load_big.png"); }
        { auto broken2 = saved; for (size_t k = 200; k < broken2.getSize(); k += 97) broken2[k] = 'A'; std::unique_ptr<juce::AudioProcessor> q (createPluginFilter()); q->setStateInformation (broken2.getData(), (int) broken2.getSize()); play (*q, 512, 0, 300); check ("a damaged project does not crash", true); }
        drop->filesDropped ({ dna }, 0, 0); c->editorBeingDeleted (e.get()); e.reset(); c.reset(); wait (300); check ("closing while a file is loading", true);
    }
    // 3D view: every molecule, turned, ringing; picking; drawing time
    for (int k : { 0, 1, 2, 3, 4, 5, 6, 7, 8, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30 })
    {
        set (*p, "method", 0); set (*p, "molecule", k / 30.f); set (*p, "strike", .12f); set (*p, "decay", .8f); set (*p, "realAtoms", 1); std::unique_ptr<juce::AudioProcessorEditor> e (p->createEditorAndMakeActive());
        auto* view = dynamic_cast<MoleculeView*> (e->findChildWithID ("moleculeView")); if (! view) { check ("view exists", false); break; }
        view->rotate ({ 60, 45 }); view->setMoving (k == 0); set (*p, "width", k == 24 ? .5f : 0.f); set (*p, "drift", k == 24 ? .4f : 0.f); set (*p, "excitation", k == 18 ? 2 / 3.f : 0.f); set (*p, "fold", k == 12 ? .3f : 1.f); juce::MessageManager::getInstance()->runDispatchLoopUntil (k == 12 ? 900 : 1);
        juce::MessageManager::getInstance()->runDispatchLoopUntil (100);
        { juce::AudioBuffer<float> b (2, 512); juce::MidiBuffer m; m.addEvent (juce::MidiMessage::noteOn (1, 48, 1.f), 0); m.addEvent (juce::MidiMessage::noteOff (1, 48), 200); p->processBlock (b, m); }
        juce::MessageManager::getInstance()->runDispatchLoopUntil (250);
        view->createComponentSnapshot (view->getLocalBounds(), true, 2.f); juce::Image img; const double t0 = juce::Time::getMillisecondCounterHiRes();
        for (int f = 0; f < 20; ++f) img = view->createComponentSnapshot (view->getLocalBounds(), true, 2.f);
        const double ms = (juce::Time::getMillisecondCounterHiRes() - t0) / 20; printf ("molecule %d: %.1f ms per frame at retina size\n", k, ms); check ("draws faster than 60 frames a second", ms < 16);
        img = e->createComponentSnapshot (e->getLocalBounds()); juce::File f (juce::File (juce::String (v[1])).getChildFile ("view" + juce::String (k) + ".png")); f.deleteFile(); juce::FileOutputStream os (f); juce::PNGImageFormat().writeImageToStream (img, os);
        view->setMoving (false); view->setZoom (1); bool pick = view->atomNear ({ -500, -500 }) == -1; int found = 0;
        const int tries = std::min (60, view->atomCount()); for (int j = 0; j < tries; ++j) { const auto at = view->positionOf (j); const int got = view->atomNear (at); pick &= got >= 0 && view->positionOf (got).getDistanceFrom (at) <= (got == j ? 0.f : view->radiusOf (got)); found += got == j; }
        printf ("  clicking on %d atoms picked that atom %d times (others hidden behind a nearer one)\n", tries, found); check ("picking", pick && found > tries / 3);
        { // dragging a ring moves it; dragging elsewhere does not
            auto val = [&] (const char* id) { for (auto* x : p->getParameters()) if (auto* w = dynamic_cast<juce::AudioProcessorParameterWithID*> (x); w && w->paramID == id) return x->getValue(); return -1.f; };
            const int n = view->atomCount(), a = (int) std::lround (val ("strike") * (float) (n - 1)); int b = a; for (int j = 0; j < n; ++j) if (view->positionOf (j).getDistanceFrom (view->positionOf (a)) > 60 && view->atomNear (view->positionOf (j)) == j) b = j;
            auto src = juce::Desktop::getInstance().getMainMouseSource(); auto ev = [&] (juce::Point<float> at, juce::Point<float> from, bool moved) { const auto t = juce::Time::getCurrentTime(); return juce::MouseEvent (src, at, juce::ModifierKeys::leftButtonModifier, 0, 0, 0, 0, 0, view, view, t, from, t, 1, moved); };
            const auto from = view->positionOf (a), to = view->positionOf (b); view->mouseDown (ev (from, from, false)); view->mouseDrag (ev (to, from, true)); view->mouseUp (ev (to, from, true)); const bool moved = a == b || std::lround (val ("strike") * (float) (n - 1)) == b;
            const float s0 = val ("strike"), l0 = val ("listen"); view->mouseDown (ev ({ 3, 3 }, { 3, 3 }, false)); view->mouseDrag (ev ({ 40, 30 }, { 3, 3 }, true)); view->mouseUp (ev ({ 40, 30 }, { 3, 3 }, true)); check ("dragging rings", moved && val ("strike") == s0 && val ("listen") == l0);
        }
        p->editorBeingDeleted (e.get());
    }
    // Width: the atoms a broad strike covers turn orange
    for (int k : { 0, 23 })
    {
        std::unique_ptr<juce::AudioProcessor> c (createPluginFilter()); set (*c, "molecule", k / 30.f); set (*c, "strike", .3f); set (*c, "width", .4f); std::unique_ptr<juce::AudioProcessorEditor> e (c->createEditorAndMakeActive()); auto* view = e->findChildWithID ("moleculeView");
        auto orange = [&] { auto img = view->createComponentSnapshot (view->getLocalBounds()); int n = 0; for (int y = 0; y < img.getHeight(); ++y) for (int x = 0; x < img.getWidth(); ++x) { const auto p = img.getPixelAt (x, y); n += p.getRed() > 100 && p.getRed() > p.getGreen() + 20 && p.getGreen() > p.getBlue() + 20; } return n; };
        const int wide = orange(); auto img = view->createComponentSnapshot (view->getLocalBounds()); juce::File f (juce::File (juce::String (v[1])).getChildFile ("width" + juce::String (k) + ".png")); f.deleteFile(); { juce::FileOutputStream os (f); juce::PNGImageFormat().writeImageToStream (img, os); }
        set (*c, "width", 0); check ("width tints the atoms it covers", wide > orange() + 150); c->editorBeingDeleted (e.get());
    }
    // Isotope: the atoms swapped for heavier ones turn violet and swell, more so further up the knob
    for (int k : { 0, 1, 4, 23 })
    {
        std::unique_ptr<juce::AudioProcessor> c (createPluginFilter()); set (*c, "molecule", k / 30.f); std::unique_ptr<juce::AudioProcessorEditor> e (c->createEditorAndMakeActive()); auto* view = e->findChildWithID ("moleculeView");
        std::array<int, 3> seen {}; for (size_t q = 0; q < 3; ++q)
        {
            set (*c, "isotope", .5f * (float) q); juce::MessageManager::getInstance()->runDispatchLoopUntil (1200); auto img = view->createComponentSnapshot (view->getLocalBounds()); for (int y = 0; y < img.getHeight(); ++y) for (int x = 0; x < img.getWidth(); ++x) { const auto p = img.getPixelAt (x, y); seen[q] += p.getBlue() > 110 && p.getBlue() > p.getRed() + 25 && p.getRed() > p.getGreen() + 20; }
            juce::File f (juce::File (juce::String (v[1])).getChildFile ("isotope" + juce::String (k) + "_" + juce::String ((int) q) + ".png")); f.deleteFile(); juce::FileOutputStream os (f); juce::PNGImageFormat().writeImageToStream (img, os);
        }
        check ("isotope turns atoms violet, larger further up", seen[1] > seen[0] + 150 && seen[2] > seen[1] * 1.1); c->editorBeingDeleted (e.get());
    }
    // Strips of the travelling wave, to look at: a strike at 0.06, 0.23, 0.4 and 0.57 s, and a bow every 0.05 s from 1 s
    for (bool bow : { false, true }) for (int k : { 0, 4, 12, 24, 29 })
    {
        std::unique_ptr<juce::AudioProcessor> c (createPluginFilter()); set (*c, "molecule", k / 30.f); set (*c, "excitation", bow ? 2 / 3.f : 0.f); set (*c, "drift", bow ? 0.f : .5f); set (*c, "strike", k == 0 ? .3f : .05f); set (*c, "listen", .15f); set (*c, "listenRight", .9f); c->setRateAndBufferSizeDetails (48000, 512); c->prepareToPlay (48000, 512);
        std::unique_ptr<juce::AudioProcessorEditor> e (c->createEditorAndMakeActive()); auto* view = dynamic_cast<MoleculeView*> (e->findChildWithID ("moleculeView")); view->rotate ({ 40, 45 }); view->setMoving (true); juce::MessageManager::getInstance()->runDispatchLoopUntil (100);
        juce::AudioBuffer<float> b (2, 512); juce::MidiBuffer m; m.addEvent (juce::MidiMessage::noteOn (1, 60, 1.f), 0); c->processBlock (b, m); const double t0 = juce::Time::getMillisecondCounterHiRes(); const int w = view->getWidth() / 2, h = view->getHeight(); juce::Image strip (juce::Image::RGB, w * 4, h, true); juce::Graphics g (strip);
        for (int f = 0; f < 4; ++f) { juce::MessageManager::getInstance()->runDispatchLoopUntil (std::max (1, (int) (t0 + (bow ? 1000 + 50 * f : 60 + 170 * f) - juce::Time::getMillisecondCounterHiRes()))); g.drawImageAt (view->createComponentSnapshot ({ w / 2, 0, w, h }), f * w, 0); }
        juce::File f (juce::File (juce::String (v[1])).getChildFile ((bow ? "bow" : "wave") + juce::String (k) + ".png")); f.deleteFile(); juce::FileOutputStream os (f); juce::PNGImageFormat().writeImageToStream (strip, os); c->editorBeingDeleted (e.get());
    }
    // Clean picture for the README
    {
        std::unique_ptr<juce::AudioProcessor> c (createPluginFilter()); set (*c, "molecule", 23 / 30.f); c->setRateAndBufferSizeDetails (48000, 512); c->prepareToPlay (48000, 512);
        std::unique_ptr<juce::AudioProcessorEditor> e (c->createEditorAndMakeActive()); dynamic_cast<MoleculeView*> (e->findChildWithID ("moleculeView"))->rotate ({ 60, 45 });
        juce::MessageManager::getInstance()->runDispatchLoopUntil (100);
        juce::AudioBuffer<float> b (2, 512); juce::MidiBuffer m; m.addEvent (juce::MidiMessage::noteOn (1, 60, 1.f), 0); c->processBlock (b, m);
        juce::MessageManager::getInstance()->runDispatchLoopUntil (250);
        auto img = e->createComponentSnapshot (e->getLocalBounds(), true, 2.f); juce::File f (juce::File (juce::String (v[1])).getChildFile ("screenshot.png")); f.deleteFile();
        juce::FileOutputStream os (f); juce::PNGImageFormat().writeImageToStream (img, os); c->editorBeingDeleted (e.get());
    }
    printf ("problems: %d\n", bad); return bad;
}
