// The density-record packings of Chen, Hu, Li, Wang and Wu (arXiv:2505.02394),
// from suboptimal sections of the Leech lattice and of P48p.
//
// See cs96_sections.h for the citation-key convention: Chlww25 is the
// authors' initials, Chen-Hu-Li-Wang-Wu, the same scheme as Cs82 and Ls71.
// Initials rather than a first-author key ("chen25") because mathematical
// authorship is alphabetical -- no one of five equal authors is the lead --
// and because "Chen" plus a year is highly collidable. The paper's refs.bib
// key is chen2025antipode.
#pragma once

#include "sphere_packing/core/packing.h"
#include "sphere_packing/lattices/p48pq.h"

#include <vector>

namespace antipode::core {

// Sections of the Leech lattice, dimensions 23, 21, 20, 19 (in that order).
// Each section's k-basis is realized at run time by searching the Leech
// minimal vectors for the paper's prescribed Gram matrix.
std::vector<PackingSpec> MakeChlww25LeechSections();

// Sections of P48p, dimensions 47, 45, 44 (in that order). The section vectors
// were harvested once by an offline pool search and are re-verified every run.
std::vector<PackingSpec>
MakeChlww25P48Sections(const lattices::P48Lattice &p48);

} // namespace antipode::core
