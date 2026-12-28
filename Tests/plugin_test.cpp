// Usage: plugin_test <folder for window pictures>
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
    { std::vector<std::vector<float>> x; for (int k : { 3, 1 }) for (float on : { 0.f, 1.f }) { set (*p, "method", 0); set (*p, "molecule", k / 8.f); set (*p, "realAtoms", on); x.push_back (play (*p, 512, 0, 300)); }
      check ("real atoms changes helicene (has hydrogen)", diff (x[0], x[1]) > 0.01f); check ("real atoms leaves the all-carbon buckyball alone", diff (x[2], x[3]) < 1e-3f);
      set (*p, "method", 1); set (*p, "molecule", 5 / 8.f); set (*p, "realAtoms", 0); r[2] = play (*p, 512, 100, 300); }
    { set (*p, "molecule", 1); set (*p, "realAtoms", 0); auto x = play (*p, 512, 0, 300); set (*p, "realAtoms", 1); auto y = play (*p, 512, 0, 300); check ("real atoms changes DNA (weak hydrogen bonds)", diff (x, y) > 0.01f);
      set (*p, "molecule", 5 / 8.f); set (*p, "realAtoms", 0); }
    juce::MemoryBlock st; p->getStateInformation (st); std::unique_ptr<juce::AudioProcessor> q (createPluginFilter());
    q->setStateInformation (st.getData(), (int) st.getSize()); auto s = play (*q, 512, 100, 300); check ("saved settings restore the sound", diff (s, r[2]) < 1e-4f);
    // Changing method while notes are ringing
    { juce::AudioBuffer<float> b (2, 512); bool fine = true; for (int k = 0; k < 90; ++k) { set (*p, "method", (k % 3) / 2.f); set (*p, "molecule", (k % 9) / 8.f); set (*p, "realAtoms", (float) (k / 7 % 2)); juce::MidiBuffer m; m.addEvent (juce::MidiMessage::noteOn (1, 40 + k % 50, 1.f), k); b.clear(); p->processBlock (b, m); for (int i = 0; i < 512; ++i) fine &= std::isfinite (b.getSample (0, i)); } check ("rapid switching while playing stays clean", fine); }
    for (int k : { 0, 5 })
    {
        set (*p, "molecule", k / 8.f); std::unique_ptr<juce::AudioProcessorEditor> e (p->createEditorAndMakeActive()); auto img = e->createComponentSnapshot (e->getLocalBounds());
        juce::File f (juce::File (juce::String (v[1])).getChildFile ("window" + juce::String (k) + ".png")); f.deleteFile(); juce::FileOutputStream os (f); juce::PNGImageFormat().writeImageToStream (img, os); p->editorBeingDeleted (e.get()); // as a host does
    }
    // 3D view: every molecule, turned, ringing; picking; drawing time
    for (int k = 0; k < 9; ++k)
    {
        set (*p, "method", 0); set (*p, "molecule", k / 8.f); set (*p, "strike", .12f); set (*p, "decay", .8f); set (*p, "realAtoms", 1); std::unique_ptr<juce::AudioProcessorEditor> e (p->createEditorAndMakeActive());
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
        for (int j = 0; j < 60; ++j) { const auto at = view->positionOf (j); const int got = view->atomNear (at); pick &= got >= 0 && view->positionOf (got).getDistanceFrom (at) <= (got == j ? 0.f : view->radiusOf (got)); found += got == j; }
        printf ("  clicking on 60 atoms picked that atom %d times (others hidden behind a nearer one)\n", found); check ("picking", pick && found > 20);
        p->editorBeingDeleted (e.get());
    }
    // Clean picture for the README
    {
        std::unique_ptr<juce::AudioProcessor> c (createPluginFilter()); set (*c, "molecule", 1 / 8.f); c->setRateAndBufferSizeDetails (48000, 512); c->prepareToPlay (48000, 512);
        std::unique_ptr<juce::AudioProcessorEditor> e (c->createEditorAndMakeActive()); dynamic_cast<MoleculeView*> (e->findChildWithID ("moleculeView"))->rotate ({ 60, 45 });
        juce::MessageManager::getInstance()->runDispatchLoopUntil (100);
        juce::AudioBuffer<float> b (2, 512); juce::MidiBuffer m; m.addEvent (juce::MidiMessage::noteOn (1, 60, 1.f), 0); c->processBlock (b, m);
        juce::MessageManager::getInstance()->runDispatchLoopUntil (250);
        auto img = e->createComponentSnapshot (e->getLocalBounds(), true, 2.f); juce::File f (juce::File (juce::String (v[1])).getChildFile ("screenshot.png")); f.deleteFile();
        juce::FileOutputStream os (f); juce::PNGImageFormat().writeImageToStream (img, os); c->editorBeingDeleted (e.get());
    }
    printf ("problems: %d\n", bad); return bad;
}
