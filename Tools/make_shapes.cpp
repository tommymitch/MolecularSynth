// Makes the built-in molecules that are worked out rather than loaded: a carbon ring, salt, ice and the HIV capsid.
// Usage: make_shapes <Tools folder> <Resources folder>
#include "write_mol.h"
#include <random>
using mol::Structure;
static int add (Structure& s, int element, double x, double y, double z, float mass = 0) { s.element.push_back (element); s.mass.push_back (mass > 0 ? mass : mol::pdb::elements()[(size_t) element].mass); for (double v : { x, y, z }) s.xyz.push_back ((float) v); return s.size() - 1; }
struct P { double x, y, z; }; static P sub (P a, P b) { return { a.x - b.x, a.y - b.y, a.z - b.z }; } static double len (P a) { return std::sqrt (a.x * a.x + a.y * a.y + a.z * a.z); }

int main (int, char** v)
{
    const std::string tools = v[1], out = v[2]; enum { C, H, N, O, S, P_ }; const int Cl = mol::pdb::findElement ("CL"), Na = mol::pdb::findElement ("NA");
    { // 60 carbons in a loop: the polymer chain with its ends joined
        Structure s; s.note = "loop"; const int n = 60; const double r = 1.27 * n / (2 * mol::pi); for (int k = 0; k < n; ++k) { const double a = 2 * mol::pi * k / n, d = k % 2 ? .42 : -.42; add (s, C, (r + d) * std::cos (a), (r + d) * std::sin (a), 0); }
        for (int k = 0; k < n; ++k) s.bonds.push_back ({ k, (k + 1) % n, 310 }); writeMol (s, out + "/carbon_ring.mol");
    }
    { // table salt: sodium and chlorine alternating in a block, each holding on to its nearest six
        Structure s; s.note = "crystal"; const int a = 7, b = 6, c = 5; auto at = [=] (int x, int y, int z) { return (x * b + y) * c + z; };
        for (int x = 0; x < a; ++x) for (int y = 0; y < b; ++y) for (int z = 0; z < c; ++z) add (s, (x + y + z) % 2 ? Cl : Na, 2.82 * x, 2.82 * y, 2.82 * z);
        for (int x = 0; x < a; ++x) for (int y = 0; y < b; ++y) for (int z = 0; z < c; ++z) { if (x + 1 < a) s.bonds.push_back ({ at (x, y, z), at (x + 1, y, z), 100 }); if (y + 1 < b) s.bonds.push_back ({ at (x, y, z), at (x, y + 1, z), 100 }); if (z + 1 < c) s.bonds.push_back ({ at (x, y, z), at (x, y, z + 1), 100 }); }
        writeMol (s, out + "/salt.mol");
    }
    { // ordinary ice: water molecules held in six-sided rings by hydrogen bonds. One hydrogen sits on every link, two belong to every oxygen
        std::vector<P> all; const double a = 4.52, h = 7.36, f[4][3] { { 1 / 3., 2 / 3., 1 / 16. }, { 2 / 3., 1 / 3., 15 / 16. - 1 }, { 2 / 3., 1 / 3., 9 / 16. }, { 1 / 3., 2 / 3., 7 / 16. } };
        for (int i = -7; i < 8; ++i) for (int j = -7; j < 8; ++j) for (int k = -3; k < 4; ++k) for (auto& q : f) { const double u = i + q[0], w = j + q[1]; all.push_back ({ a * (u - w / 2), a * w * std::sqrt (3) / 2, h * (k + q[2]) }); }
        std::vector<std::vector<int>> near (all.size()); for (size_t i = 0; i < all.size(); ++i) for (size_t j = 0; j < all.size(); ++j) if (i != j && len (sub (all[i], all[j])) < 3.1) near[i].push_back ((int) j);
        std::vector<char> in (all.size()); for (size_t i = 0; i < all.size(); ++i) in[i] = near[i].size() == 4 && std::hypot (all[i].x, all[i].y) < 10.2 && std::abs (all[i].z) < 6.5; // a six-sided-ish slab
        for (bool again = true; again;) { again = false; for (size_t i = 0; i < all.size(); ++i) if (in[i]) { int d = 0; for (int j : near[i]) d += in[(size_t) j]; if (d < 2) { in[i] = 0; again = true; } } }
        // Walk every link once, always leaving each water by a new link: the direction of travel says who owns the hydrogen, so ownership comes out even
        std::vector<std::array<int, 2>> links; std::vector<std::vector<int>> of (all.size() + 1); const int joker = (int) all.size(); auto link = [&] (int i, int j) { of[(size_t) i].push_back ((int) links.size()); of[(size_t) j].push_back ((int) links.size()); links.push_back ({ i, j }); };
        for (size_t i = 0; i < all.size(); ++i) if (in[i]) for (int j : near[i]) if (in[(size_t) j] && (int) i < j) link ((int) i, j);
        for (size_t i = 0; i < all.size(); ++i) if (of[i].size() % 2) link ((int) i, joker);
        std::mt19937 dice (7); for (auto& o : of) std::shuffle (o.begin(), o.end(), dice); std::vector<char> used (links.size()); std::vector<std::array<int, 2>> owned; // owner, other
        for (size_t start = 0; start < of.size(); ++start) for (bool moved = true; moved;) { moved = false; int i = (int) start; for (bool step = true; step;) { step = false; for (int q : of[(size_t) i]) if (! used[(size_t) q]) { used[(size_t) q] = 1; const int j = links[(size_t) q][0] == i ? links[(size_t) q][1] : links[(size_t) q][0]; if (i != joker && j != joker) owned.push_back ({ i, j }); i = j; step = moved = true; break; } } }
        Structure s; s.note = "crystal"; std::vector<int> id (all.size(), -1), hydrogens (all.size(), 0); for (size_t i = 0; i < all.size(); ++i) if (in[i]) id[i] = add (s, O, all[i].x, all[i].y, all[i].z);
        auto hydrogen = [&] (int i, int j) { const auto d = sub (all[(size_t) j], all[(size_t) i]); const double l = .98 / len (d); const auto& p = all[(size_t) i]; const int q = add (s, H, p.x + d.x * l, p.y + d.y * l, p.z + d.z * l); s.bonds.push_back ({ id[(size_t) i], q, 553 }); ++hydrogens[(size_t) i]; return q; };
        for (auto& w : owned) { const int q = hydrogen (w[0], w[1]); s.bonds.push_back ({ q, id[(size_t) w[1]], mol::pdb::hydrogenBond }); }
        for (size_t i = 0; i < all.size(); ++i) if (in[i]) { for (int j : near[i]) if (! in[(size_t) j] && hydrogens[i] < 2) hydrogen ((int) i, j); if (hydrogens[i] != 2) { printf ("water with %d hydrogens\n", hydrogens[i]); return 1; } } // at the surface they point outwards
        writeMol (mol::pdb::largestPiece (s), out + "/ice.mol");
    }
    { // the HIV capsid: one point for each ring of five or six proteins, linked to the rings around it
        std::ifstream f (tools + "/capsid_centres.txt"); Structure s; s.note = "one point per ring of proteins"; std::string l; std::set<std::pair<int, int>> links; int k = 0;
        while (std::getline (f, l)) { std::istringstream t (l); double x, y, z; int size, j; t >> x >> y >> z >> size; add (s, size == 5 ? P_ : C, x, y, z, 12.011f * (float) size); while (t >> j) links.insert ({ std::min (k, j), std::max (k, j) }); ++k; }
        for (auto& q : links) s.bonds.push_back ({ q.first, q.second, 310 }); writeMol (s, out + "/hiv_capsid.mol");
    }
}
