// Solves a molecule and writes it in the plugin's own format.
#pragma once
#include "../Source/PdbLoader.h"
#include <cstdio>
#include <fstream>
inline void writeMol (const mol::Structure& s, const std::string& path)
{
    const auto p = mol::build (s); std::ofstream o (path, std::ios::binary); auto put = [&o] (auto& x) { o.write (reinterpret_cast<const char*> (x.data()), (long) (x.size() * 4)); };
    const auto& m = p->shape; std::vector<int> head { m.n, m.e }; put (head); put (m.src); put (m.dst); put (m.element); put (m.xyz);
    for (auto* q : { &p->shape, &p->real }) { put (q->mass); put (q->k); put (q->lam); put (q->V); }
    int weak = 0; for (char w : m.weak) weak += w; printf ("%s: %s, %d atoms, %d bonds, %d of them weak\n", path.c_str(), s.note.c_str(), m.n, m.e / 2, weak / 2);
    for (auto* q : { &p->shape, &p->real }) { for (int k = 0; k < 7; ++k) printf (" %.2f", std::sqrt (q->lam[(size_t) k] / q->lam[0])); puts (q == &p->shape ? "  shape only" : "  real atoms"); }
}
