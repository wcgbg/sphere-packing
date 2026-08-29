// The four antipode packings of Conway-Sloane 1996 (Invent. Math. 123,
// 309-313) from sections of P48, in dimensions 47, 46, 45, 44.
//
// Citation-key convention for the catalogue modules: <author initials><2-digit
// year>, CamelCased, however many authors -- Cs82 (Conway-Sloane 1982,
// Laminated lattices), Cs96 (this file), Ls71 (Leech-Sloane), Chlww25
// (Chen-Hu-Li-Wang-Wu, arXiv:2505.02394; refs.bib key chen2025antipode).
// Initials keep the scheme uniform and respect alphabetical authorship.
// V20/V22 in leech_packings are exempt: those are the packings' published
// names, not author keys. chain_sections is exempt too: its sections are
// results of this paper, not a reproduction of someone else's.
#pragma once

#include "sphere_packing/core/packing.h"
#include "sphere_packing/lattices/p48pq.h"

#include <vector>

namespace antipode::core {

// The four packings in dimensions 47, 46, 45, 44 from sections of P48
// (K = sqrt(3) times A1, A2, A3, D4). Returned in that order.
std::vector<PackingSpec> MakeCs96P48Sections(const lattices::P48Lattice &p48);

} // namespace antipode::core
