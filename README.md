# Molecular Synth

![Molecular Synth playing a buckyball](docs/screenshot.png)

One instrument, three ways of sounding the same molecule (`Source/Engine.h`): resonators, mass-spring, waveguide.

    cmake -B build -DJUCE_PATH=/path/to/JUCE      # defaults to ~/Development/Libs/JUCE
    cmake --build build -j8                       # app, AU and VST3 in build/MolecularSynth_artefacts/Release

- **Real atoms** uses atomic masses and AMBER ff99SB bond strengths; off, every atom and bond is alike and only shape matters.
  The all-carbon molecules sound the same either way. DNA's hydrogen bond strength is a rough estimate.
- From the Protein Data Bank: DNA 1BNA, lysozyme 1GWD, insulin 4INS (chains A and B), collagen 1CAG (a collagen-like peptide), green fluorescent protein 1EMA. Olanzapine is from PubChem. The dendrimer's 3D positions are only a layout.
- **Load...** (or drop a file on the window) opens a PDB file from the [Protein Data Bank](https://www.rcsb.org) or elsewhere. Up to 700 atoms are used as they are;
  bigger molecules are simplified, first by dropping hydrogen, then to the backbone, then to one point per residue. Only the largest connected piece is played.
  The molecule is saved inside the project, so the file is not needed again.
- Settings apply from the next note; gain applies immediately.
- Notes that would need more than about 60% of a CPU core play an octave down (highest notes on lysozyme and DNA with the waveguide).
- Picture (`Source/MoleculeView.h`, `Source/Vibration.h`): drag to turn, scroll to zoom. Pink and green are opposite directions of movement.
  It is driven by the resonances, slowed so the lowest is 0.7 Hz (those that would show above 12 Hz are left out) and faded in real time. "Move atoms" directions are illustrative.
- `Tools/make_molecules.py <pdb folder> Resources` rebuilds the molecule data (needs numpy, scipy). `Tools/make_from_pdb.cpp` makes insulin, collagen, GFP and olanzapine from `Tools/pdb`.
- Protein hydrogen bonds are found with the Kabsch-Sander energy test. The built-in lysozyme leaves them out; load 1GWD to hear it with them.
- Tests: `Tests/engine_test.cpp` (tuning, stability, level, CPU), `Tests/loader_test.cpp` (PDB files) and the `plugin_test` target.

## Credits
The original prototypes were made by Harri Renney, using mass-spring (finite difference) and waveguide methods to turn
molecular structures into playable physical models. This version is a new implementation that builds on that work.
