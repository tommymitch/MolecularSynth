// Usage: loader_test <Resources folder> <folder of PDB files> <Tools/pdb folder>. Loads real files and compares with the built-in molecules.
#include "../Source/PdbLoader.h"
#include <chrono>
#include <cstdio>
#include <fstream>
#include <iterator>
using namespace mol;
static std::string slurp (const std::string& p) { std::ifstream f (p, std::ios::binary); return { std::istreambuf_iterator<char> (f), {} }; }
int main (int, char** v)
{
    int bad = 0; auto check = [&bad] (bool ok, const std::string& what) { printf ("%s  %s\n", ok ? "ok  " : "FAIL", what.c_str()); bad += ! ok; };
    const std::string R = std::string (v[1]) + "/", D = std::string (v[2]) + "/", T = std::string (v[3]) + "/";
    struct Case { std::string file, builtin; double shape, real; }; // how closely each set of pitches must match the built-in
    for (auto& c : std::vector<Case> { { D + "graphene_with_bonds.pdb", "graphene", 1e-3, 1e-3 }, { D + "graphene.pdb", "graphene", 1e-3, 1e-3 }, { D + "buckyball.pdb", "buckyball", 1e-3, 1e-3 }, { D + "nanotube.pdb", "nanotube", 1e-3, .07 /* bond lengths vary in the file; the built-in treats them as equal */ },
                                       { D + "helicene.pdb", "helicene", 1e-3, .05 }, { D + "1gwd.pdb", "lysozyme", 1e-3, .05 }, { T + "1bna.pdb", "dna", 1e-3, 1e-3 }, { T + "1cag.pdb", "collagen", 1e-6, 1e-6 }, { T + "1ema.pdb", "gfp", 1e-6, 1e-6 }, { D + "neuraminidase.pdb", "", 0, 0 } })
    {
        const auto name = c.file.substr (c.file.rfind ('/') + 1); const auto text = slurp (c.file); if (text.empty()) { check (false, "missing " + name); continue; }
        Structure s; const auto t0 = std::chrono::steady_clock::now(); const auto err = readPdb (text, s, c.builtin != "lysozyme" /* the built-in one is only the chain and its sulphur bridges */); if (! err.empty()) { check (false, name + ": " + err); continue; }
        const auto t1 = std::chrono::steady_clock::now(); const auto p = build (s); const auto t2 = std::chrono::steady_clock::now(); auto sec = [] (auto a, auto b) { return std::chrono::duration<double> (b - a).count(); };
        printf ("%s: %s, %zu bonds, read %.2fs, solved %.2fs\n", name.c_str(), s.note.c_str(), s.bonds.size(), sec (t0, t1), sec (t1, t2));
        double worst = 0; for (auto* m : { &p->shape, &p->real }) for (int k = 0; k < m->m; k += 7) for (int i = 0; i < m->n; ++i) // does K u = w^2 M u hold?
        {
            double f = 0; const auto u = [&] (int j) { return (double) m->V[(size_t) (j * m->m + k)]; }; for (int q = m->first[(size_t) i]; q < m->first[(size_t) i + 1]; ++q) f += m->k[(size_t) q] * (u (i) - u (m->dst[(size_t) q]));
            worst = std::max (worst, std::abs (f - m->lam[(size_t) k] * m->mass[(size_t) i] * u (i)));
        }
        check (worst < 1e-5, "vibrations satisfy the physics");
        if (c.builtin.empty()) continue;
        const auto data = slurp (R + c.builtin + ".mol"); Molecule a, b; a.load (data.data(), false); b.load (data.data(), true); bool same = a.n == p->shape.n && a.e == p->shape.e; double ds = 0, dr = 0;
        if (same) for (int k = 0; k < 12; ++k) { auto r = [k] (const Molecule& m) { return std::sqrt (m.lam[(size_t) k] / m.lam[0]); }; ds = std::max (ds, std::abs (r (p->shape) / r (a) - 1.0)); dr = std::max (dr, std::abs (r (p->real) / r (b) - 1.0)); }
        printf ("      atoms %d / %d, bonds %d / %d, pitch differences: shape %.5f, real atoms %.5f\n", p->shape.n, a.n, p->shape.e / 2, a.e / 2, ds, dr); check (same && ds < c.shape && dr < c.real, "matches the built-in " + c.builtin);
    }
    // Awkward input must give a message, never a crash
    const auto dna = slurp (T + "1bna.pdb"); Structure s; std::string junk (5000, '\0'); for (size_t k = 0; k < junk.size(); ++k) junk[k] = (char) (k * 7919 % 251);
    for (auto& [text, what] : std::vector<std::pair<std::string, std::string>> { { "", "empty file" }, { junk, "binary junk" }, { "data_1ABC\nloop_\n", "mmCIF" }, { "ATOM  \nHETATM 1\nCONECT\nCONECT abc\nATOM      1  C   LIG A   1      xx.xxx  nan     inf\n", "broken lines" },
        { "HETATM    1  O   LIG A   1       0.000   0.000   0.000  1.00  0.00           O  \n", "single atom" }, { "HETATM    1  O   HOH A   1       0.000   0.000   0.000  1.00  0.00           O  \n", "only water" } })
    { const auto e = readPdb (text, s); check (! e.empty(), what + " -> " + e); }
    int failed = 0; for (size_t cut = 0; cut < dna.size(); cut += 997) { Structure t; readPdb (dna.substr (0, cut), t); failed += t.size() > Molecule::maxAtoms; } check (failed == 0, "files cut off at any point");
    { // six-way joint uses the wider waveguide
        std::string t; const float d[7][3] { { 0, 0, 0 }, { 2, 0, 0 }, { -2, 0, 0 }, { 0, 2, 0 }, { 0, -2, 0 }, { 0, 0, 2 }, { 0, 0, -2 } }; char l[100];
        for (int k = 0; k < 7; ++k) { snprintf (l, sizeof l, "HETATM%5d %-4s LIG A   1    %8.3f%8.3f%8.3f  1.00  0.00          %2s\n", k + 1, k ? "N" : "FE", (double) d[k][0], (double) d[k][1], (double) d[k][2], k ? "N" : "FE"); t += l; }
        t += "CONECT    1    2    3    4    5\nCONECT    1    6    7\n"; Structure q; const auto e = readPdb (t, q); check (e.empty() && q.size() == 7, "atom with six bonds " + e);
        if (e.empty()) { const auto p = build (q); Synth y; y.prepare (48000); Settings g; g.method = Waveguide; y.noteOn (p->real, g, 60, 1); std::vector<float> x (48000); y.render (x.data(), 48000); float pk = 0; for (float z : x) pk = std::max (pk, std::isfinite (z) ? std::abs (z) : 1e9f); check (p->real.slots == 6 && pk > .001f && pk < 2, "it plays: peak " + std::to_string (pk)); }
    }
    printf ("problems: %d\n", bad); return bad != 0;
}
