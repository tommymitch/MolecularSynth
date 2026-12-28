// Makes built-in molecules from PDB files, using the plugin's own loader. Usage: make_from_pdb <in.pdb> <out.mol> [chains to keep, e.g. AB] [contacts: also link chains that only touch]
#include "../Source/PdbLoader.h"
#include <cstdio>
#include <fstream>
int main (int c, char** v)
{
    if (c < 3) return 1; std::ifstream f (v[1]); std::string l, text; const std::string chains = c > 3 ? v[3] : "";
    while (std::getline (f, l)) if (chains.empty() || (l.rfind ("ATOM", 0) == 0 && chains.find (l[21]) != std::string::npos) || l.rfind ("CONECT", 0) == 0) text += l + "\n";
    mol::Structure s; const auto error = mol::readPdb (text, s, true, c > 4); if (! error.empty()) { puts (error.c_str()); return 1; }
    const auto p = mol::build (s); std::ofstream o (v[2], std::ios::binary); auto put = [&o] (auto& x) { o.write (reinterpret_cast<const char*> (x.data()), (long) (x.size() * 4)); };
    const auto& m = p->shape; std::vector<int> head { m.n, m.e }; put (head); put (m.src); put (m.dst); put (m.element); put (m.xyz);
    for (auto* q : { &p->shape, &p->real }) { put (q->mass); put (q->k); put (q->lam); put (q->V); }
    int weak = 0; for (char w : m.weak) weak += w; printf ("%s: %s, %d bonds, %d of them hydrogen bonds\n", v[2], s.note.c_str(), m.e / 2, weak / 2);
    for (auto* q : { &p->shape, &p->real }) { for (int k = 0; k < 7; ++k) printf (" %.2f", std::sqrt (q->lam[(size_t) k] / q->lam[0])); puts (q == &p->shape ? "  shape only" : "  real atoms"); }
}
