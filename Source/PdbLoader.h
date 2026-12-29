// Turns a PDB file into a playable molecule (no JUCE): reads atoms, works out bonds, simplifies big molecules, solves the vibrations.
#pragma once
#include "Engine.h"
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <sstream>
#include <string>

namespace mol
{
// Everything needed to rebuild a molecule. Small enough to keep inside a saved project.
struct Structure
{
    struct Bond { int a, b; float k; };      // k in AMBER units, kcal/mol/A^2
    std::string note;                        // how it was simplified
    std::vector<int> element; std::vector<float> mass, xyz; std::vector<Bond> bonds;
    int size() const { return (int) element.size(); }
};

namespace pdb
{
struct Element { const char* symbol; float mass, radius; bool metal; }; // covalent radius in A. The first six match the built-in molecules
inline const std::vector<Element>& elements()
{
    static const std::vector<Element> e { { "C", 12.011f, .76f, false }, { "H", 1.008f, .31f, false }, { "N", 14.007f, .71f, false }, { "O", 15.999f, .66f, false },
        { "S", 32.06f, 1.05f, false }, { "P", 30.974f, 1.07f, false }, { "F", 18.998f, .57f, false }, { "CL", 35.45f, 1.02f, false }, { "BR", 79.904f, 1.2f, false },
        { "I", 126.904f, 1.39f, false }, { "B", 10.81f, .84f, false }, { "SI", 28.085f, 1.11f, false }, { "SE", 78.971f, 1.2f, false }, { "D", 2.014f, .31f, false },
        { "NA", 22.99f, 1.66f, true }, { "K", 39.098f, 2.03f, true }, { "MG", 24.305f, 1.41f, true }, { "CA", 40.078f, 1.76f, true }, { "MN", 54.938f, 1.39f, true },
        { "FE", 55.845f, 1.32f, true }, { "CO", 58.933f, 1.26f, true }, { "NI", 58.693f, 1.24f, true }, { "CU", 63.546f, 1.32f, true }, { "ZN", 65.38f, 1.22f, true },
        { "AG", 107.868f, 1.45f, true }, { "CD", 112.414f, 1.44f, true }, { "PT", 195.084f, 1.36f, true }, { "AU", 196.967f, 1.36f, true }, { "HG", 200.592f, 1.32f, true } };
    return e;
}
inline int findElement (const std::string& s) { for (size_t k = 0; k < elements().size(); ++k) if (s == elements()[k].symbol) return (int) k; return -1; }

struct Atom { float x[3]; int element, residue; std::string name; };
struct Residue { std::string type; char chain; };

inline std::string field (const std::string& l, size_t at, size_t len)
{
    if (at >= l.size()) return {}; auto s = l.substr (at, len); const auto a = s.find_first_not_of (" \t\r"), b = s.find_last_not_of (" \t\r");
    s = a == std::string::npos ? std::string() : s.substr (a, b - a + 1); for (auto& c : s) c = (char) std::toupper ((unsigned char) c); return s;
}
inline bool number (const std::string& s, float& v) { char* end = nullptr; v = std::strtof (s.c_str(), &end); return ! s.empty() && *end == 0 && std::isfinite (v); }

constexpr float hydrogenBond = 10; // a rough estimate, as for the built-in DNA
constexpr float contact = 5;       // chains merely packed together: rougher still
constexpr float bridge = 166;      // sulphur to sulphur
inline float strength (int a, int b, float d)
{
    if (a > b) std::swap (a, b); enum { C, H, N, O, S, P };
    if (a == C) switch (b) { case C: return d > 1.46f ? 310.f : 469.f; case H: return 367; case N: return d > 1.43f ? 337.f : 450.f; case O: return d > 1.3f ? 320.f : 570.f; case S: return 227; default: break; }
    if (a == H) switch (b) { case N: return 434; case O: return 553; case S: return 274; default: break; }
    if (a == O && b == P) return d > 1.54f ? 230.f : 525.f;
    if (a == S && b == S) return bridge;
    return elements()[(size_t) a].metal || elements()[(size_t) b].metal ? 100.f : 230.f; // anything else: a middling guess
}

// Keeps only the largest connected piece, since separate pieces cannot pass vibrations to each other.
inline Structure largestPiece (const Structure& s)
{
    std::vector<int> root ((size_t) s.size()); std::iota (root.begin(), root.end(), 0);
    auto find = [&root] (int i) { while (root[(size_t) i] != i) i = root[(size_t) i] = root[(size_t) root[(size_t) i]]; return i; };
    for (auto& b : s.bonds) root[(size_t) find (b.a)] = find (b.b);
    std::vector<int> count (root.size(), 0), to (root.size(), -1); for (int i = 0; i < s.size(); ++i) ++count[(size_t) find (i)];
    Structure r; r.note = s.note; if (root.empty()) return r; const int best = (int) (std::max_element (count.begin(), count.end()) - count.begin());
    for (int i = 0; i < s.size(); ++i) if (find (i) == best)
    {
        const auto q = (size_t) i; to[q] = r.size(); r.element.push_back (s.element[q]); r.mass.push_back (s.mass[q]); r.xyz.insert (r.xyz.end(), s.xyz.begin() + i * 3, s.xyz.begin() + i * 3 + 3);
    }
    for (auto b : s.bonds) if (to[(size_t) b.a] >= 0) r.bonds.push_back ({ to[(size_t) b.a], to[(size_t) b.b], b.k });
    return r;
}
}

// Reads PDB text. Returns an error message, or an empty string if all went well.
inline std::string readPdb (const std::string& text, Structure& result, bool proteinHydrogenBonds = true, bool contacts = false)
{
    using namespace pdb;
    std::vector<Atom> atoms; std::vector<Residue> residues; std::map<int, int> serial; std::vector<std::pair<int, int>> listed; std::set<std::string> seenAtoms;
    std::istringstream in (text); std::string l, lastResidue; bool sawCif = false, modelDone = false;
    while (std::getline (in, l))
    {
        if (l.rfind ("data_", 0) == 0) sawCif = true;
        if (l.rfind ("ENDMDL", 0) == 0) modelDone = true; // files with several models: use the first
        if ((l.rfind ("ATOM  ", 0) == 0 || l.rfind ("HETATM", 0) == 0) && ! modelDone)
        {
            Atom a; const auto type = field (l, 17, 3); if (type == "HOH" || type == "WAT" || type == "DOD" || type == "TIP") continue;
            if (! (number (field (l, 30, 8), a.x[0]) && number (field (l, 38, 8), a.x[1]) && number (field (l, 46, 8), a.x[2]))) continue;
            a.name = field (l, 12, 4); const auto residue = l.substr (17, 10);
            if (! seenAtoms.insert (residue + a.name + (a.name.empty() ? std::to_string (atoms.size()) : "") + (l.size() > 16 && l[16] == ' ' ? field (l, 6, 5) : "")).second) continue; // alternative positions: use the first
            if (l.size() > 16 && l[16] != ' ' && l[16] != 'A' && l[16] != '1') { bool have = false; for (size_t k = atoms.size(); k-- > 0 && residue == lastResidue && atoms[k].residue == (int) residues.size() - 1;) have |= atoms[k].name == a.name; if (have) continue; }
            a.element = findElement (field (l, 76, 2));
            if (a.element < 0) // no element column: work it out from the name
            {
                std::string s; for (char c : a.name) if (std::isalpha ((unsigned char) c)) s += c;
                if (l[12] != ' ' && ! std::isdigit ((unsigned char) l[12]) && s.size() >= 2) a.element = findElement (s.substr (0, 2));
                if (a.element < 0 && ! s.empty()) a.element = findElement (s.substr (0, 1));
                if (a.element < 0) continue;
            }
            if (residue != lastResidue) { lastResidue = residue; residues.push_back ({ type, l[21] }); }
            a.residue = (int) residues.size() - 1; float n = 0; if (number (field (l, 6, 5), n)) serial[(int) n] = (int) atoms.size();
            atoms.push_back (a); if (atoms.size() > 200000) return "This file is too big.";
        }
        if (l.rfind ("CONECT", 0) == 0)
        {
            float from = 0, to = 0; if (! number (field (l, 6, 5), from)) continue;
            for (size_t p = 11; p < 31; p += 5) if (number (field (l, p, 5), to)) listed.push_back ({ (int) from, (int) to });
        }
    }
    if (atoms.empty()) return sawCif ? "This is an mmCIF file. Please download the PDB format instead." : "No atoms found. Is this a PDB file?";

    // Bonds: atoms that are close enough together, plus any the file lists.
    const int N = (int) atoms.size(); auto dist = [&atoms] (int i, int j) { float s = 0; for (int k = 0; k < 3; ++k) { const float d = atoms[(size_t) i].x[k] - atoms[(size_t) j].x[k]; s += d * d; } return std::sqrt (s); };
    std::map<std::pair<int, int>, float> found; auto key = [] (int i, int j) { return std::make_pair (std::min (i, j), std::max (i, j)); };
    std::vector<int> byX ((size_t) N); std::iota (byX.begin(), byX.end(), 0); std::sort (byX.begin(), byX.end(), [&] (int i, int j) { return atoms[(size_t) i].x[0] < atoms[(size_t) j].x[0]; });
    std::vector<std::pair<int, int>> paired; // hydrogen bonds between DNA / RNA bases
    auto isBase = [&] (int i) { const auto& t = residues[(size_t) atoms[(size_t) i].residue].type; return (t.size() == 1 || (t.size() == 2 && t[0] == 'D')) && std::string ("ACGTU").find (t.back()) != std::string::npos ? t.back() : ' '; };
    auto matches = [&] (int i, int j)
    {
        const char a = isBase (i), b = isBase (j); const auto n = atoms[(size_t) i].name + "-" + atoms[(size_t) j].name;
        return (a == 'G' && b == 'C' && (n == "O6-N4" || n == "N1-N3" || n == "N2-O2")) || (a == 'A' && (b == 'T' || b == 'U') && (n == "N6-O4" || n == "N1-N3"));
    };
    for (size_t p = 0; p < byX.size(); ++p) for (size_t q = p + 1; q < byX.size(); ++q)
    {
        const int i = byX[p], j = byX[q]; const auto &a = atoms[(size_t) i], &b = atoms[(size_t) j]; if (b.x[0] - a.x[0] > 3.5f) break;
        const float d = dist (i, j); if (d > 3.5f || d < 0.4f) continue;
        const auto &ea = elements()[(size_t) a.element], &eb = elements()[(size_t) b.element];
        if (! ea.metal && ! eb.metal && ! (ea.radius < .4f && eb.radius < .4f) && d < ea.radius + eb.radius + 0.3f) found[key (i, j)] = strength (a.element, b.element, d);
        else if (d > 2.4f && a.residue != b.residue && (matches (i, j) || matches (j, i))) paired.push_back ({ i, j });
    }
    { // a real base pair has at least two hydrogen bonds; a single one is a chance near miss
        std::map<std::pair<int, int>, int> count; for (auto [i, j] : paired) ++count[key (atoms[(size_t) i].residue, atoms[(size_t) j].residue)];
        paired.erase (std::remove_if (paired.begin(), paired.end(), [&] (auto& x) { return count[key (atoms[(size_t) x.first].residue, atoms[(size_t) x.second].residue)] < 2; }), paired.end());
    }
    for (auto [f, t] : listed) if (serial.count (f) && serial.count (t) && f != t) { const int i = serial[f], j = serial[t]; found.emplace (key (i, j), strength (atoms[(size_t) i].element, atoms[(size_t) j].element, dist (i, j))); }
    { // files holding only one atom per residue: join neighbours along the chain
        int ca = 0; for (auto& a : atoms) ca += a.name == "CA" || a.name == "P"; if (ca > N * 9 / 10) for (int i = 1; i < N; ++i) if (dist (i - 1, i) < 7.5f) found.emplace (key (i - 1, i), 310.f);
    }
    if (found.empty()) return "No bonds found between the atoms.";
    { // no atom may have more bonds than the waveguide has room for; hydrogen has one
        std::vector<std::vector<std::pair<float, int>>> of ((size_t) N); for (auto& [k, s] : found) { const float d = dist (k.first, k.second); of[(size_t) k.first].push_back ({ d, k.second }); of[(size_t) k.second].push_back ({ d, k.first }); }
        for (int i = 0; i < N; ++i) { auto& v = of[(size_t) i]; const size_t most = elements()[(size_t) atoms[(size_t) i].element].radius < .4f ? 1 : (size_t) Molecule::maxSlots; std::sort (v.begin(), v.end()); for (size_t k = most; k < v.size(); ++k) found.erase (key (i, v[k].second)); }
    }

    // Hydrogen bonds that hold a protein's fold together, from N-H to O=C along the backbone. Uses the Kabsch-Sander energy
    // test, the usual way of assigning protein structure. Each N-H keeps its strongest bond.
    std::vector<std::pair<int, int>> folds; std::vector<int> carbonOf ((size_t) N, -1); // carbonOf: the C that carries each backbone O
    std::vector<std::set<int>> joined (residues.size()); std::vector<int> heavy ((size_t) N, 0), before ((size_t) N, -1);
    for (auto& [k, v] : found)
    {
        const auto i = (size_t) k.first, j = (size_t) k.second; const auto &a = atoms[i], &b = atoms[j]; heavy[i] += b.element != 1; heavy[j] += a.element != 1;
        if (a.residue != b.residue) { joined[(size_t) a.residue].insert (b.residue); joined[(size_t) b.residue].insert (a.residue); if (a.name == "C" && b.name == "N") before[j] = k.first; if (b.name == "C" && a.name == "N") before[i] = k.second; }
        else { if (a.name == "C" && b.name == "O") carbonOf[j] = k.first; if (b.name == "C" && a.name == "O") carbonOf[i] = k.second; }
    }
    if (proteinHydrogenBonds)
    {
        std::vector<int> oxygenOf ((size_t) N, -1), oxygens; for (int i : byX) if (carbonOf[(size_t) i] >= 0) { oxygens.push_back (i); oxygenOf[(size_t) carbonOf[(size_t) i]] = i; }
        for (int i = 0; i < N; ++i)
        {
            const int c = before[(size_t) i]; if (c < 0 || oxygenOf[(size_t) c] < 0 || heavy[(size_t) i] > 2) continue; // no N-H here (proline, or the start of a chain)
            Atom h = atoms[(size_t) i]; const auto &pc = atoms[(size_t) c], &po = atoms[(size_t) oxygenOf[(size_t) c]]; const float co = dist (c, oxygenOf[(size_t) c]); for (int k = 0; k < 3; ++k) h.x[k] += (pc.x[k] - po.x[k]) / co; // where the hydrogen sits
            auto toH = [&] (int j) { float s = 0; for (int k = 0; k < 3; ++k) { const float d = atoms[(size_t) j].x[k] - h.x[k]; s += d * d; } return std::max (0.5f, std::sqrt (s)); };
            float best = -0.5f; int bestO = -1; const float x = atoms[(size_t) i].x[0];
            auto from = std::lower_bound (oxygens.begin(), oxygens.end(), x - 5.2f, [&] (int j, float v) { return atoms[(size_t) j].x[0] < v; });
            for (; from != oxygens.end() && atoms[(size_t) *from].x[0] < x + 5.2f; ++from)
            {
                const int O = *from, C = carbonOf[(size_t) O]; if (std::abs (atoms[(size_t) O].residue - atoms[(size_t) i].residue) < 2 || dist (i, O) > 5.2f) continue;
                const float energy = 27.9f * (1 / std::max (0.5f, dist (i, O)) + 1 / toH (C) - 1 / toH (O) - 1 / std::max (0.5f, dist (i, C))); if (energy < best) { best = energy; bestO = O; }
            }
            if (bestO >= 0) folds.push_back ({ i, bestO });
        }
    }
    // Optional: weak links where separate chains pack against each other, for bundles that have no bonds between them.
    std::vector<std::pair<int, int>> packed;
    if (contacts) for (size_t p = 0; p < byX.size(); ++p) if (atoms[(size_t) byX[p]].name == "CA") for (size_t q = p + 1; q < byX.size() && atoms[(size_t) byX[q]].x[0] - atoms[(size_t) byX[p]].x[0] < 8; ++q)
        if (const int i = byX[p], j = byX[q]; atoms[(size_t) j].name == "CA" && residues[(size_t) atoms[(size_t) i].residue].chain != residues[(size_t) atoms[(size_t) j].residue].chain && dist (i, j) < 8) packed.push_back ({ i, j });
    // Unusual residues in the middle of a chain, such as GFP's glowing centre, are kept whole so the backbone stays joined.
    std::vector<int> parts (residues.size(), 0); for (auto& a : atoms) parts[(size_t) a.residue] += a.name == "N" || a.name == "CA" || a.name == "C" || a.name == "P" || a.name == "O3'" || a.name == "O3*";
    auto linker = [&] (int r) { return joined[(size_t) r].size() >= 2 && parts[(size_t) r] < 2; };

    // Try every atom first, then simpler and simpler versions until it fits.
    auto subset = [&] (auto keep, const char* note)
    {
        Structure s; s.note = note; std::vector<int> to ((size_t) N, -1);
        for (int i = 0; i < N; ++i) if (keep (i)) { to[(size_t) i] = s.size(); const auto& a = atoms[(size_t) i]; s.element.push_back (std::min (a.element, 255)); s.mass.push_back (elements()[(size_t) a.element].mass); s.xyz.insert (s.xyz.end(), a.x, a.x + 3); }
        for (auto& [k, v] : found) if (to[(size_t) k.first] >= 0 && to[(size_t) k.second] >= 0) s.bonds.push_back ({ to[(size_t) k.first], to[(size_t) k.second], v });
        std::map<std::pair<int, int>, float> links; // base pairs, moved to the backbone if the bases are gone
        for (auto [i, j] : paired)
        {
            if (to[(size_t) i] >= 0 && to[(size_t) j] >= 0) { links[key (to[(size_t) i], to[(size_t) j])] += hydrogenBond; continue; }
            int c[2] { -1, -1 }; for (int side = 0; side < 2; ++side) { const int r = atoms[(size_t) (side ? j : i)].residue; for (int q = 0; q < N; ++q) if (atoms[(size_t) q].residue == r && to[(size_t) q] >= 0 && (atoms[(size_t) q].name == "C4'" || atoms[(size_t) q].name == "C4*")) c[side] = to[(size_t) q]; }
            if (c[0] >= 0 && c[1] >= 0) links[key (c[0], c[1])] += hydrogenBond;
        }
        for (auto [i, j] : folds) { const int a = to[(size_t) i], b = to[(size_t) j] >= 0 ? to[(size_t) j] : to[(size_t) carbonOf[(size_t) j]]; if (a >= 0 && b >= 0) links[key (a, b)] = hydrogenBond; }
        for (auto [i, j] : packed) if (to[(size_t) i] >= 0 && to[(size_t) j] >= 0) links.emplace (key (to[(size_t) i], to[(size_t) j]), contact);
        std::vector<int> degree ((size_t) s.size(), 0); for (auto& b : s.bonds) { ++degree[(size_t) b.a]; ++degree[(size_t) b.b]; }
        for (auto& [k, v] : links) if (degree[(size_t) k.first] < Molecule::maxSlots && degree[(size_t) k.second] < Molecule::maxSlots) { ++degree[(size_t) k.first]; ++degree[(size_t) k.second]; s.bonds.push_back ({ k.first, k.second, v }); }
        return largestPiece (s);
    };
    auto named = [&] (int i, std::initializer_list<const char*> n) { for (auto* x : n) if (atoms[(size_t) i].name == x) return true; return false; };
    auto finish = [&] (const Structure& s) { result = s; result.note = s.note + ", " + std::to_string (s.size()) + " of " + std::to_string (s.note == "one point per residue" ? (int) residues.size() : N) + (s.note == "one point per residue" ? " residues" : " atoms"); return std::string(); };
    auto fits = [] (const Structure& s) { return s.size() >= 3 && s.size() <= Molecule::maxAtoms; };

    if (auto s = subset ([] (int) { return true; }, "every atom"); fits (s)) return finish (s); else if (s.size() < 3) return "This molecule is too small to ring: it needs at least three joined atoms.";
    if (auto s = subset ([&] (int i) { return elements()[(size_t) atoms[(size_t) i].element].radius > .4f; }, "without hydrogen"); fits (s)) return finish (s);
    std::set<int> bridged; for (auto& [k, v] : found) if (named (k.first, { "SG" }) && named (k.second, { "SG" })) { bridged.insert (atoms[(size_t) k.first].residue); bridged.insert (atoms[(size_t) k.second].residue); }
    if (auto s = subset ([&] (int i) { return named (i, { "N", "CA", "C", "P", "O5'", "C5'", "C4'", "C3'", "O3'", "O5*", "C5*", "C4*", "C3*", "O3*" }) || (named (i, { "CB", "SG" }) && bridged.count (atoms[(size_t) i].residue)) || (linker (atoms[(size_t) i].residue) && atoms[(size_t) i].element != 1); }, "backbone only"); fits (s)) return finish (s);

    Structure s; s.note = "one point per residue"; std::vector<float> weight (residues.size(), 0.f); std::vector<int> rep (residues.size(), -1); // each residue carries its whole weight
    for (int i = 0; i < N; ++i) { const auto r = (size_t) atoms[(size_t) i].residue; weight[r] += elements()[(size_t) atoms[(size_t) i].element].mass; if (rep[r] < 0 || named (i, { "CA", "C4'", "C4*" })) rep[r] = i; }
    for (size_t r = 0; r < residues.size(); ++r) { s.element.push_back (0); s.mass.push_back (weight[r]); s.xyz.insert (s.xyz.end(), atoms[(size_t) rep[r]].x, atoms[(size_t) rep[r]].x + 3); }
    std::map<std::pair<int, int>, float> links;
    for (auto& [k, v] : found) { const int a = atoms[(size_t) k.first].residue, b = atoms[(size_t) k.second].residue; if (a != b) links[key (a, b)] = std::max (links[key (a, b)], named (k.first, { "SG" }) ? bridge : 310.f); }
    for (auto [i, j] : paired) { auto& v = links[key (atoms[(size_t) i].residue, atoms[(size_t) j].residue)]; if (v < 100) v += hydrogenBond; }
    for (auto [i, j] : folds) { auto& v = links[key (atoms[(size_t) i].residue, atoms[(size_t) j].residue)]; if (v < 100) v += hydrogenBond; }
    std::vector<int> degree (residues.size(), 0); for (auto& [k, v] : links) if (degree[(size_t) k.first] < Molecule::maxSlots && degree[(size_t) k.second] < Molecule::maxSlots) { ++degree[(size_t) k.first]; ++degree[(size_t) k.second]; s.bonds.push_back ({ k.first, k.second, v }); }
    s = largestPiece (s); if (fits (s)) return finish (s);
    return "This molecule is too big: even one point per residue gives " + std::to_string (s.size()) + " points, and the limit is " + std::to_string (Molecule::maxAtoms) + ".";
}

// Eigenvalues (ascending) and eigenvectors of a symmetric n x n matrix. On return a[k * n + i] is entry i of vector k.
// Householder reduction then implicit QL: the public-domain EISPACK / JAMA method, laid out so the inner loops run through memory in order.
inline void solveSymmetric (std::vector<double>& a, int n, std::vector<double>& d)
{
    std::vector<double> e ((size_t) n, 0.0); d.assign ((size_t) n, 0.0);
    auto V = [&a, n] (int i, int j) -> double& { return a[(size_t) j * (size_t) n + (size_t) i]; }; double* D = d.data(); double* E = e.data();
    for (int j = 0; j < n; ++j) D[j] = V (n - 1, j);
    for (int i = n - 1; i > 0; --i)
    {
        double scale = 0, h = 0; for (int k = 0; k < i; ++k) scale += std::abs (D[k]);
        if (scale == 0) { E[i] = D[i - 1]; for (int j = 0; j < i; ++j) { D[j] = V (i - 1, j); V (i, j) = 0; V (j, i) = 0; } }
        else
        {
            for (int k = 0; k < i; ++k) { D[k] /= scale; h += D[k] * D[k]; }
            double f = D[i - 1], g = f > 0 ? -std::sqrt (h) : std::sqrt (h); E[i] = scale * g; h -= f * g; D[i - 1] = f - g; for (int j = 0; j < i; ++j) E[j] = 0;
            for (int j = 0; j < i; ++j)
            {
                f = D[j]; V (j, i) = f; g = E[j] + V (j, j) * f; const double* v = &V (0, j); 
                for (int k = j + 1; k < i; ++k) { g += v[k] * D[k]; E[k] += v[k] * f; }
                E[j] = g;
            }
            f = 0; for (int j = 0; j < i; ++j) { E[j] /= h; f += E[j] * D[j]; }
            const double hh = f / (h + h); for (int j = 0; j < i; ++j) E[j] -= hh * D[j];
            for (int j = 0; j < i; ++j) { f = D[j]; g = E[j]; double* v = &V (0, j); for (int k = j; k < i; ++k) v[k] -= f * E[k] + g * D[k]; D[j] = V (i - 1, j); V (i, j) = 0; }
        }
        D[i] = h;
    }
    for (int i = 0; i < n - 1; ++i)
    {
        V (n - 1, i) = V (i, i); V (i, i) = 1; const double h = D[i + 1]; double* u = &V (0, i + 1);
        if (h != 0)
        {
            for (int k = 0; k <= i; ++k) D[k] = u[k] / h;
            for (int j = 0; j <= i; ++j) { double g = 0; double* v = &V (0, j); for (int k = 0; k <= i; ++k) g += u[k] * v[k]; for (int k = 0; k <= i; ++k) v[k] -= g * D[k]; }
        }
        for (int k = 0; k <= i; ++k) u[k] = 0;
    }
    for (int j = 0; j < n; ++j) { D[j] = V (n - 1, j); V (n - 1, j) = 0; }
    V (n - 1, n - 1) = 1;
    for (int i = 1; i < n; ++i) E[i - 1] = E[i];
    E[n - 1] = 0; double f = 0, tst = 0; const double eps = std::pow (2.0, -52.0);
    for (int l = 0; l < n; ++l)
    {
        tst = std::max (tst, std::abs (D[l]) + std::abs (E[l])); int m = l; while (m < n - 1 && std::abs (E[m]) > eps * tst) ++m;
        if (m > l) for (int turns = 0; turns < 200; ++turns)
        {
            double g = D[l], p = (D[l + 1] - g) / (2 * E[l]), r = std::hypot (p, 1.0); if (p < 0) r = -r;
            D[l] = E[l] / (p + r); D[l + 1] = E[l] * (p + r); const double dl1 = D[l + 1]; double h = g - D[l]; for (int i = l + 2; i < n; ++i) D[i] -= h;
            f += h; p = D[m]; double c = 1, c2 = 1, c3 = 1, s = 0, s2 = 0; const double el1 = E[l + 1];
            for (int i = m - 1; i >= l; --i)
            {
                c3 = c2; c2 = c; s2 = s; g = c * E[i]; h = c * p; r = std::hypot (p, E[i]); E[i + 1] = s * r; s = E[i] / r; c = p / r; p = c * D[i] - s * g; D[i + 1] = h + s * (c * g + s * D[i]);
                double* __restrict v0 = &V (0, i); double* __restrict v1 = &V (0, i + 1); for (int k = 0; k < n; ++k) { const double t = v1[k]; v1[k] = s * v0[k] + c * t; v0[k] = c * v0[k] - s * t; }
            }
            p = -s * s2 * c3 * el1 * E[l] / dl1; E[l] = s * p; D[l] = c * p; if (std::abs (E[l]) <= eps * tst) break;
        }
        D[l] += f; E[l] = 0;
    }
    std::vector<int> o ((size_t) n); std::iota (o.begin(), o.end(), 0); std::sort (o.begin(), o.end(), [&d] (int x, int y) { return d[(size_t) x] < d[(size_t) y]; });
    std::vector<double> a2 (a.size()), d2 (d.size()); for (int k = 0; k < n; ++k) { d2[(size_t) k] = d[(size_t) o[(size_t) k]]; std::copy_n (a.begin() + (long) o[(size_t) k] * n, n, a2.begin() + (long) k * n); }
    a.swap (a2); d.swap (d2);
}

// Solves the vibrations, giving the molecule as a pure shape and with real atoms.
struct Pair { Molecule shape, real; };
inline std::unique_ptr<Pair> build (const Structure& s)
{
    const int n = s.size(); const auto nn = (size_t) n; float strongest = 0; for (auto& b : s.bonds) strongest = std::max (strongest, b.k);
    auto solve = [&] (bool real, std::vector<double>& lam)
    {
        std::vector<double> K (nn * nn, 0.0), r (nn, 1.0); if (real) for (size_t i = 0; i < nn; ++i) r[i] = 1 / std::sqrt (s.mass[i] / 12.011);
        for (auto& b : s.bonds) { const double k = real ? b.k / strongest : 1.0; const auto i = (size_t) b.a, j = (size_t) b.b; K[i * nn + i] += k; K[j * nn + j] += k; K[i * nn + j] -= k; K[j * nn + i] -= k; }
        for (size_t i = 0; i < nn; ++i) for (size_t j = 0; j < nn; ++j) K[i * nn + j] *= r[i] * r[j];
        solveSymmetric (K, n, lam); for (size_t k = 0; k < nn; ++k) for (size_t i = 0; i < nn; ++i) K[k * nn + i] *= r[i];
        return K;
    };
    std::vector<double> lamR, lamS; const auto R = solve (true, lamR); bool plain = true; for (auto& b : s.bonds) plain &= b.k == strongest; for (float m : s.mass) plain &= std::abs (m - 12.011f) < 1e-3f;
    const auto Sh = plain ? R : solve (false, lamS); if (plain) lamS = lamR;
    std::vector<int> order (nn), place (nn); std::iota (order.begin(), order.end(), 0); std::stable_sort (order.begin(), order.end(), [&] (int i, int j) { return R[nn + (size_t) i] < R[nn + (size_t) j]; });
    for (size_t i = 0; i < nn; ++i) place[(size_t) order[i]] = (int) i;

    // Centre it and turn its widest side to the viewer, without mirroring
    double mid[3] {}; for (size_t i = 0; i < nn; ++i) for (size_t c = 0; c < 3; ++c) mid[c] += s.xyz[i * 3 + c] / (double) n;
    std::vector<double> C (9, 0.0), w; for (size_t i = 0; i < nn; ++i) for (size_t p = 0; p < 3; ++p) for (size_t q = 0; q < 3; ++q) C[p * 3 + q] += (s.xyz[i * 3 + p] - mid[p]) * (s.xyz[i * 3 + q] - mid[q]);
    solveSymmetric (C, 3, w); const double *z = &C[0], *y = &C[3], *x = &C[6]; const double det = x[0] * (y[1] * z[2] - y[2] * z[1]) - x[1] * (y[0] * z[2] - y[2] * z[0]) + x[2] * (y[0] * z[1] - y[1] * z[0]);
    std::vector<float> xyz (nn * 3); float big = 1e-6f;
    for (size_t i = 0; i < nn; ++i) { const auto q = (size_t) order[i] * 3; double v[3]; for (size_t c = 0; c < 3; ++c) v[c] = s.xyz[q + c] - mid[c]; auto dot = [&v] (const double* t) { return (float) (v[0] * t[0] + v[1] * t[1] + v[2] * t[2]); };
        xyz[i * 3] = dot (x); xyz[i * 3 + 1] = -dot (y); xyz[i * 3 + 2] = dot (z) * (det < 0 ? -1.f : 1.f); for (size_t c = 0; c < 3; ++c) big = std::max (big, std::abs (xyz[i * 3 + c])); }
    for (auto& v : xyz) v /= big;

    std::vector<std::array<int, 3>> directed; for (size_t b = 0; b < s.bonds.size(); ++b) { const int i = place[(size_t) s.bonds[b].a], j = place[(size_t) s.bonds[b].b]; directed.push_back ({ i, j, (int) b }); directed.push_back ({ j, i, (int) b }); }
    std::sort (directed.begin(), directed.end());
    auto out = std::make_unique<Pair>();
    for (int real = 0; real < 2; ++real)
    {
        auto& m = real ? out->real : out->shape; const auto& U = real ? R : Sh; const auto& lam = real ? lamR : lamS; m.n = n; m.m = n - 1; m.e = (int) directed.size(); m.xyz = xyz;
        for (auto& q : directed) { const float k = s.bonds[(size_t) q[2]].k / strongest; m.src.push_back (q[0]); m.dst.push_back (q[1]); m.k.push_back (real ? k : 1.f); m.weak.push_back (k < 0.1f); m.link.push_back (k < 0.1f || s.bonds[(size_t) q[2]].k == pdb::bridge); }
        for (int i : order) { m.element.push_back (s.element[(size_t) i]); m.mass.push_back (real ? s.mass[(size_t) i] / 12.011f : 1.f); }
        const auto mm = (size_t) m.m; m.V.resize (nn * mm); for (size_t k = 0; k < mm; ++k) { m.lam.push_back ((float) std::max (lam[k + 1], 1e-9)); for (size_t i = 0; i < nn; ++i) m.V[i * mm + k] = (float) U[(k + 1) * nn + (size_t) order[i]]; }
        m.connect();
    }
    return out;
}

// Isotopes: a scattering of atoms swapped for heavier ones. Up to half way it is real chemistry: more and more atoms, up to about half,
// become deuterium, carbon-13, nitrogen-15, oxygen-18 or sulphur-34. Beyond that they grow heavier than any real atom of their kind.
inline void makeHeavy (Molecule& m, float amount)
{
    m.heavy.assign ((size_t) m.n, 0.f); uint32_t dice = 12345; const float spread = std::min (1.f, 2 * amount), beyond = std::max (0.f, 2 * amount - 1);
    for (size_t j = 0; j < (size_t) m.n; ++j)
    {
        dice = dice * 1664525u + 1013904223u; const float turn = (float) (dice >> 8) / 16777216.f, swapped = std::clamp ((spread * 0.6f - turn) / 0.1f, 0.f, 1.f); // each atom has its own turn, always the same
        const int e = m.element[j]; const float heavier = e == 1 ? 1.998f : e == 0 ? 1.083f : e == 2 ? 1.071f : e == 3 ? 1.125f : e == 4 ? 1.062f : 1.05f; m.heavy[j] = swapped; m.mass[j] *= 1 + swapped * (heavier - 1 + 2 * beyond);
    }
}

// The same molecule with its cross-links (hydrogen bonds and sulphur bridges) loosened, and with heavier isotopes. fold: 1 as found in nature, 0 undone.
// Atoms keep their order, so strike and listening points stay put. Takes up to about a third of a second.
inline std::unique_ptr<Molecule> refold (const Molecule& from, float fold, float isotope = 0)
{
    auto out = std::make_unique<Molecule> (from); auto& m = *out; const auto n = (size_t) m.n, mm = (size_t) m.m; m.fold = fold; if (isotope > 0) makeHeavy (m, isotope);
    std::vector<int> root (n); std::iota (root.begin(), root.end(), 0); auto find = [&root] (int i) { while (root[(size_t) i] != i) i = root[(size_t) i] = root[(size_t) root[(size_t) i]]; return i; };
    int pieces = m.n; for (size_t q = 0; q < (size_t) m.e; ++q) if (! m.link[q]) if (const int a = find (m.src[q]), b = find (m.dst[q]); a != b) { root[(size_t) a] = b; --pieces; }
    // Separate strands must stay just about joined. This is weak enough for each to ring almost alone, but not so weak that
    // the strands sliding past each other becomes a very low note with everything else out of hearing.
    const float least = pieces > 1 ? 0.001f : 0.f;
    for (size_t q = 0; q < (size_t) m.e; ++q) if (m.link[q]) m.k[q] = std::min (from.k[q], least + (from.k[q] - least) * fold * fold * fold); // cubed: most of the audible change is at the loose end
    std::vector<double> K (n * n, 0.0), r (n), lam; for (size_t i = 0; i < n; ++i) r[i] = 1 / std::sqrt ((double) m.mass[i]);
    for (size_t q = 0; q < (size_t) m.e; ++q) { const auto i = (size_t) m.src[q], j = (size_t) m.dst[q]; K[i * n + i] += m.k[q] * r[i] * r[i]; K[i * n + j] -= m.k[q] * r[i] * r[j]; }
    solveSymmetric (K, m.n, lam);
    for (size_t k = 0; k < mm; ++k) { m.lam[k] = (float) std::max (lam[k + 1], 1e-9); for (size_t i = 0; i < n; ++i) m.V[i * mm + k] = (float) (K[(k + 1) * n + i] * r[i]); }
    m.connect(); return out;
}
}
