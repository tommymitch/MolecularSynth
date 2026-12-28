# Molecular Synth

![Molecular Synth playing a buckyball](docs/screenshot.png)

One instrument, three ways of sounding the same molecule (`Source/Engine.h`): resonators, mass-spring, waveguide.

    cmake -B build -DJUCE_PATH=/path/to/JUCE      # defaults to ~/Development/Libs/JUCE
    cmake --build build -j8                       # app, AU and VST3 in build/MolecularSynth_artefacts/Release

- Settings apply from the next note; gain applies immediately.
- Notes that would need more than about half a CPU core play an octave down (highest notes on lysozyme with the waveguide).
- Picture (`Source/MoleculeView.h`, `Source/Vibration.h`): drag to turn, scroll to zoom. Pink and green are opposite directions of movement.
  It is driven by the resonances, slowed so the lowest is 0.7 Hz (those that would show above 12 Hz are left out) and faded in real time. "Move atoms" directions are illustrative.
- `Tools/make_molecules.py <pdb folder> Resources` rebuilds the molecule data (needs numpy, scipy).
- Tests: `Tests/engine_test.cpp` (tuning, stability, level, CPU) and the `plugin_test` target.

## Credits
The original prototypes were made by Harri Renney, using mass-spring (finite difference) and waveguide methods to turn
molecular structures into playable physical models. This version is a new implementation that builds on that work.
