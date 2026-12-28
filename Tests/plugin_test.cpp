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
    { std::vector<std::vector<float>> x; for (int k : { 3, 1 }) for (float on : { 0.f, 1.f }) { set (*p, "method", 0); set (*p, "molecule", k / 13.f); set (*p, "realAtoms", on); x.push_back (play (*p, 512, 0, 300)); }
      check ("real atoms changes helicene (has hydrogen)", diff (x[0], x[1]) > 0.01f); check ("real atoms leaves the all-carbon buckyball alone", diff (x[2], x[3]) < 1e-3f);
      set (*p, "method", 1); set (*p, "molecule", 5 / 13.f); set (*p, "realAtoms", 0); r[2] = play (*p, 512, 100, 300); }
    { set (*p, "molecule", 8 / 13.f); set (*p, "realAtoms", 0); auto x = play (*p, 512, 0, 300); set (*p, "realAtoms", 1); auto y = play (*p, 512, 0, 300); check ("real atoms changes DNA (weak hydrogen bonds)", diff (x, y) > 0.01f);
      set (*p, "molecule", 5 / 13.f); set (*p, "realAtoms", 0); }
    juce::MemoryBlock st; p->getStateInformation (st); std::unique_ptr<juce::AudioProcessor> q (createPluginFilter());
    q->setStateInformation (st.getData(), (int) st.getSize()); auto s = play (*q, 512, 100, 300); check ("saved settings restore the sound", diff (s, r[2]) < 1e-4f);
    // Changing method while notes are ringing
    { juce::AudioBuffer<float> b (2, 512); bool fine = true; for (int k = 0; k < 90; ++k) { set (*p, "method", (k % 3) / 2.f); set (*p, "molecule", (k % 14) / 13.f); set (*p, "realAtoms", (float) (k / 7 % 2)); juce::MidiBuffer m; m.addEvent (juce::MidiMessage::noteOn (1, 40 + k % 50, 1.f), k); b.clear(); p->processBlock (b, m); for (int i = 0; i < 512; ++i) fine &= std::isfinite (b.getSample (0, i)); } check ("rapid switching while playing stays clean", fine); }
    for (int k : { 0, 5 })
    {
        set (*p, "molecule", k / 13.f); std::unique_ptr<juce::AudioProcessorEditor> e (p->createEditorAndMakeActive()); auto img = e->createComponentSnapshot (e->getLocalBounds());
        juce::File f (juce::File (juce::String (v[1])).getChildFile ("window" + juce::String (k) + ".png")); f.deleteFile(); juce::FileOutputStream os (f); juce::PNGImageFormat().writeImageToStream (img, os); p->editorBeingDeleted (e.get()); // as a host does
    }
    // The grouped menu: every molecule appears once, and choosing one selects it and nothing else
    {
        std::unique_ptr<juce::AudioProcessorEditor> e (p->createEditorAndMakeActive()); auto* box = dynamic_cast<juce::ComboBox*> (e->findChildWithID ("moleculeMenu")); juce::RangedAudioParameter* mp = nullptr;
        for (auto* x : p->getParameters()) if (auto* r2 = dynamic_cast<juce::RangedAudioParameter*> (x); r2 && r2->paramID == "molecule") mp = r2;
        bool fine = box != nullptr && box->getNumItems() == 14; std::set<int> ids; for (int k = 0; fine && k < 14; ++k)
        {
            const int id = box->getItemId (k); ids.insert (id); box->setSelectedId (id, juce::sendNotificationSync); fine &= juce::roundToInt (mp->convertFrom0to1 (mp->getValue())) == id - 1 && mp->getCurrentValueAsText() == box->getText();
        }
        check ("menu choices select the right molecule", fine && ids.size() == 14);
        bool back = true; for (int k = 0; k < 14; ++k) { mp->setValueNotifyingHost ((float) k / 13.f); juce::MessageManager::getInstance()->runDispatchLoopUntil (5); back &= box->getSelectedId() == k + 1; } check ("automation moves the menu", back);
        p->editorBeingDeleted (e.get());
    }
    // Loading: through the window, as dropping a file does
    {
        auto wait = [] (int ms) { juce::MessageManager::getInstance()->runDispatchLoopUntil (ms); }; std::unique_ptr<juce::AudioProcessor> c (createPluginFilter());
        set (*c, "molecule", 9 / 13.f); set (*c, "method", 0); set (*c, "realAtoms", 1); auto silent = play (*c, 512, 0, 300); check ("no file loaded: silence, no crash", *std::max_element (silent.begin(), silent.end()) == 0);
        std::unique_ptr<juce::AudioProcessorEditor> e (c->createEditorAndMakeActive()); e->createComponentSnapshot (e->getLocalBounds()); auto* drop = dynamic_cast<juce::FileDragAndDropTarget*> (e.get());
        auto picture = [&] (const char* n) { auto img = e->createComponentSnapshot (e->getLocalBounds()); juce::File f (juce::File (juce::String (v[1])).getChildFile (n)); f.deleteFile(); juce::FileOutputStream os (f); juce::PNGImageFormat().writeImageToStream (img, os); };
        const juce::String dna (juce::String (v[2]) + "/1bna.pdb"); check ("window accepts a PDB and refuses other files", drop->isInterestedInFileDrag ({ dna }) && ! drop->isInterestedInFileDrag ({ "/tmp/song.wav" }));
        set (*c, "molecule", 0); drop->filesDropped ({ dna }, 0, 0); wait (2000);
        auto a = play (*c, 512, 0, 300); set (*c, "molecule", 8 / 13.f); auto b = play (*c, 512, 0, 300); check ("loading 1BNA sounds the same as the built-in DNA", diff (a, b) < 0.01f && *std::max_element (a.begin(), a.end()) > 0.02f); set (*c, "molecule", 9 / 13.f);
        juce::MemoryBlock saved; c->getStateInformation (saved); std::unique_ptr<juce::AudioProcessor> d (createPluginFilter()); d->setStateInformation (saved.getData(), (int) saved.getSize()); auto again = play (*d, 512, 0, 300);
        check ("a saved project brings the loaded molecule back", diff (a, again) < 1e-3f); printf ("      saved project size: %d KB\n", (int) saved.getSize() / 1024);
        juce::File broken (juce::File (juce::String (v[1])).getChildFile ("broken.pdb")); broken.replaceWithText ("not a molecule"); drop->filesDropped ({ broken.getFullPathName() }, 0, 0); wait (500); picture ("load_error.png");
        auto kept = play (*c, 512, 0, 300); check ("a bad file leaves the current molecule alone", diff (a, kept) < 1e-4f);
        if (v[3] != nullptr) { drop->filesDropped ({ juce::String (v[3]) }, 0, 0); juce::AudioBuffer<float> x (2, 512); bool fine = true; for (int k = 0; k < 100; ++k) { juce::MidiBuffer m; m.addEvent (juce::MidiMessage::noteOn (1, 50 + k % 12, 1.f), 0); m.addEvent (juce::MidiMessage::noteOff (1, 50 + k % 12), 100); c->processBlock (x, m); for (int q = 0; q < 512; ++q) fine &= std::isfinite (x.getSample (0, q)); wait (10); } check ("loading while notes are playing", fine); wait (300); picture ("load_big.png"); }
        { auto broken2 = saved; for (size_t k = 200; k < broken2.getSize(); k += 97) broken2[k] = 'A'; std::unique_ptr<juce::AudioProcessor> q (createPluginFilter()); q->setStateInformation (broken2.getData(), (int) broken2.getSize()); play (*q, 512, 0, 300); check ("a damaged project does not crash", true); }
        drop->filesDropped ({ dna }, 0, 0); c->editorBeingDeleted (e.get()); e.reset(); c.reset(); wait (300); check ("closing while a file is loading", true);
    }
    // 3D view: every molecule, turned, ringing; picking; drawing time
    for (int k : { 0, 1, 2, 3, 4, 5, 6, 7, 8, 10, 11, 12, 13 })
    {
        set (*p, "method", 0); set (*p, "molecule", k / 13.f); set (*p, "strike", .12f); set (*p, "decay", .8f); set (*p, "realAtoms", 1); std::unique_ptr<juce::AudioProcessorEditor> e (p->createEditorAndMakeActive());
        auto* view = dynamic_cast<MoleculeView*> (e->findChildWithID ("moleculeView")); if (! view) { check ("view exists", false); break; }
        view->rotate ({ 60, 45 }); view->setMoving (k == 0);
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
        p->editorBeingDeleted (e.get());
    }
    // Clean picture for the README
    {
        std::unique_ptr<juce::AudioProcessor> c (createPluginFilter()); set (*c, "molecule", 1 / 13.f); c->setRateAndBufferSizeDetails (48000, 512); c->prepareToPlay (48000, 512);
        std::unique_ptr<juce::AudioProcessorEditor> e (c->createEditorAndMakeActive()); dynamic_cast<MoleculeView*> (e->findChildWithID ("moleculeView"))->rotate ({ 60, 45 });
        juce::MessageManager::getInstance()->runDispatchLoopUntil (100);
        juce::AudioBuffer<float> b (2, 512); juce::MidiBuffer m; m.addEvent (juce::MidiMessage::noteOn (1, 60, 1.f), 0); c->processBlock (b, m);
        juce::MessageManager::getInstance()->runDispatchLoopUntil (250);
        auto img = e->createComponentSnapshot (e->getLocalBounds(), true, 2.f); juce::File f (juce::File (juce::String (v[1])).getChildFile ("screenshot.png")); f.deleteFile();
        juce::FileOutputStream os (f); juce::PNGImageFormat().writeImageToStream (img, os); c->editorBeingDeleted (e.get());
    }
    printf ("problems: %d\n", bad); return bad;
}
