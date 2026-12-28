// Makes built-in molecules from PDB files, using the plugin's own loader. Usage: make_from_pdb <in.pdb> <out.mol> [chains to keep, e.g. AB] [contacts: also link chains that only touch]
#include "write_mol.h"
int main (int c, char** v)
{
    if (c < 3) return 1; std::ifstream f (v[1]); std::string l, text; const std::string chains = c > 3 ? v[3] : "";
    while (std::getline (f, l)) if (chains.empty() || (l.rfind ("ATOM", 0) == 0 && chains.find (l[21]) != std::string::npos) || l.rfind ("CONECT", 0) == 0) text += l + "\n";
    mol::Structure s; const auto error = mol::readPdb (text, s, true, c > 4); if (! error.empty()) { puts (error.c_str()); return 1; }
    writeMol (s, v[2]);
}
