# Molecular Synth

![Molecular Synth playing the COVID envelope protein](docs/screenshot.png)

One instrument, three ways of sounding the same molecule (`Source/Engine.h`): resonators, mass-spring, waveguide.

    cmake -B build -DJUCE_PATH=/path/to/JUCE      # defaults to ~/Development/Libs/JUCE
    cmake --build build -j8                       # app, AU and VST3 in build/MolecularSynth_artefacts/Release

- **Real atoms** uses atomic masses and AMBER ff99SB bond strengths; off, every atom and bond is alike and only shape matters.
  The all-carbon molecules sound the same either way. DNA's hydrogen bond strength is a rough estimate.
- From the Protein Data Bank: DNA 1BNA, lysozyme 1GWD, insulin 4INS (chains A and B), collagen 1CAG (a collagen-like peptide), green fluorescent protein 1EMA. HIV protease 1HSG, the COVID spike's receptor-binding domain 6M0J (chain E), the COVID envelope protein 7K3G (first model). Transfer RNA is 1EHZ and the amyloid fibril 2BEG (first model). Olanzapine, LSD, serotonin and dodecahedrane are from PubChem. The dendrimer's 3D positions are only a layout.
- The HIV capsid is 3J3Q, a whole shell of 1,356 proteins, as one point for each of its 228 rings of six or (orange) five, all links alike (`Tools/capsid_centres.py`). Cyclodextrin is PDB ligand BCD, chlorophyll (type a) is CLA.
  `Tools/make_shapes.cpp` works out the carbon ring, salt, ice, Mobius strip, carbon doughnut and zeolite (sodalite). The Mobius strip and doughnut are graphene bent round, with every bond alike; nobody has made exactly these. Salt links only nearest neighbours, all equally; ice uses the same rough hydrogen bond strength as DNA, and Fold loosens it.
- **Load...** (or drop a file on the window) opens a PDB file from the [Protein Data Bank](https://www.rcsb.org) or elsewhere. Up to 700 atoms are used as they are;
  bigger molecules are simplified, first by dropping hydrogen, then to the backbone, then to one point per residue. Only the largest connected piece is played.
  The molecule is saved inside the project, so the file is not needed again.
- **Fold** loosens hydrogen bonds and sulphur bridges, then solves the vibrations again in the background (up to about a third of a second). Molecules made of
  separate strands keep a trace of their links, so they never quite come apart. Fast automation of Fold may lag, including when bouncing offline.
- **Voices:** picking a molecule loads strike and listening points, hardness, decay and damping worked out from its structure (`Source/Voicing.h`). Which way these go follows from
  the structure; how far is a matter of taste. You hear how fast the listening atoms move, which brings out the overtones. With Resonators, vibrations that stretch weak links also fade sooner.
- **Size tuning** plays big molecules lower and small ones higher, in whole octaves.
- **Excitation:** a strike, a noise burst, or a bow or breath that sounds while the key or sustain pedal is held. **Blow** is rushing air mixed with soft puffs at the note's pitch, both wavering a little; it is not a simulation of a mouthpiece. The bow is a steady train of slips at the note's pitch, not a friction simulation.
- **Width** spreads the strike over the atoms around the struck one, by distance through space. A broad mallet wakes the slow, whole-molecule vibrations and leaves the fine ones quiet. The atoms it pushes turn orange in the picture.
- **Harmonic** pulls each overtone towards the nearest true harmonic of the note. In between, neighbours beat against each other. Mass-spring notes are then played by the equivalent bank of resonators, as real springs keep the overtones they have.
  With Waveguide, which is harmonic already, it narrows the shimmer round each harmonic.
- **Drift** makes the two listening points swap places and back as each note rings, walking along the bonds by the straightest of the shortest ways (blue dots in the picture), up to four times a second. In mono they walk to the struck atom and back.
  Quiet atoms on the way are turned up a little to keep the level even.
- **Isotope** swaps a random scattering of atoms (always the same ones) for heavier isotopes; they turn violet in the picture, and grow with the knob. Up to 50% it is real chemistry, with about half the atoms becoming deuterium, carbon-13 and so on.
  Beyond that they grow heavier than any real atom of their kind. The note stays in tune and the overtones shift. Like Fold, it is worked out in the background.
- **Temperature** makes every overtone wander slowly in pitch, by up to about a third of a semitone either way, while the note itself stays put, and makes notes fade up to three times as fast. Mass-spring notes are then played by resonators. It is an effect, not a simulation of heat.
- **Stereo** listens at two atoms. Drag the rings to move them, or right-click an atom for left and shift-right-click for right. Projects saved before stereo existed open in mono.
- Settings apply from the next note; volume applies immediately.
- **Chords:** up to 16 notes, and always at least eight. Mass-spring notes that would need more than about 7% of a CPU core are played by an equivalent bank of resonators.
- **Waveguide** treats every bond as a tube one cycle of the note long, so the molecule's vibrations gather just above and below each harmonic. It is always played by resonators
  (up to 40 harmonics and the strongest vibrations). It departs from a literal network of tubes in three ways: the harmonics themselves are strengthened to hold the pitch (more so when many slow vibrations crowd round the note), wide vibrations
  fade sooner, and notes start with the vibrations already spread out, because a real wave would reach the listening atom late on low notes.
- Picture (`Source/MoleculeView.h`, `Source/Vibration.h`): drag to turn, scroll to zoom. Pink and green are opposite directions of movement.
  A strike raises a small bump that spreads from atom to atom along the bonds, reflects and settles; the bow sends out ripples, as fine as each molecule can carry to its far end (uneven or solid ones trap the finest), with their strength evened out along the way. It is built from the molecule's own vibrations, slowed so that a wave takes a little over half a second
  to cross, whatever the note, and it fades with the Decay knob, though a short decay is stretched so that you can see the wave. Faint movement is exaggerated. "Move atoms" directions are illustrative.
- `Tools/make_molecules.py <pdb folder> Resources` rebuilds the molecule data (needs numpy, scipy). `Tools/make_from_pdb.cpp` makes the other proteins and small molecules from `Tools/pdb`; `Tools/sdf_to_pdb.py` converts PubChem files for it.
  The envelope protein's five helices are joined by estimated contacts (`make_from_pdb 7k3g_model1.pdb out.mol ABCDE contacts`). Loading 7K3G yourself plays one helix.
- Protein hydrogen bonds are found with the Kabsch-Sander energy test. The built-in lysozyme leaves them out; load 1GWD to hear it with them.
- Window: `Source/Look.h` holds the colours and drawing styles.
- Tests: `Tests/engine_test.cpp` (tuning, stability, level, CPU), `Tests/loader_test.cpp` (PDB files) and the `plugin_test` target.

## Credits
<picture><source media="(prefers-color-scheme: dark)" srcset="docs/logos/mica-lab-white.svg"><img src="docs/logos/mica-lab-black.svg" alt="Mica Lab" height="48"></picture>

The original prototypes were made by Harri Renney, using mass-spring (finite difference) and waveguide methods to turn
molecular structures into playable physical models. This version is a new implementation that builds on that work.

## Funding
Supported by a UK Research and Innovation (UKRI) Future Leaders Fellowship, reference `MR/X036103/1`, and by an APEX award, reference `APX\R1\180118`, from the British Academy, the Royal Academy of Engineering and the Royal Society, with generous support from the Leverhulme Trust.

<picture><source media="(prefers-color-scheme: dark)" srcset="docs/logos/ukri-white.svg"><img src="docs/logos/ukri-colour.svg" alt="UK Research and Innovation" height="60"></picture>

<picture><source media="(prefers-color-scheme: dark)" srcset="docs/logos/british-academy-white.png"><img src="docs/logos/british-academy-black.png" alt="The British Academy" height="50"></picture>&nbsp;&nbsp;&nbsp;&nbsp;
<picture><source media="(prefers-color-scheme: dark)" srcset="docs/logos/royal-academy-of-engineering-white.png"><img src="docs/logos/royal-academy-of-engineering-black.png" alt="Royal Academy of Engineering" height="50"></picture>&nbsp;&nbsp;&nbsp;&nbsp;
<img src="docs/logos/royal-society.png" alt="The Royal Society" height="70">&nbsp;&nbsp;&nbsp;&nbsp;
<picture><source media="(prefers-color-scheme: dark)" srcset="docs/logos/leverhulme-trust-white.png"><img src="docs/logos/leverhulme-trust-blue.png" alt="Leverhulme Trust" height="34"></picture>
