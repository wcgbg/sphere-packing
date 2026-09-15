// Lattice reduction and short-vector enumeration.
//
// EnumerateGramVectorsExact uses rational Fincke--Pohst enumeration with
// integer coordinate bounds. The other enumeration APIs use double navigation
// with a fixed safety margin and exact leaf checks: returned vectors are valid,
// but completeness needs independent certification. fplll supplies reduction.
#pragma once

#include "sphere_packing/base/exact.h"

#include <functional>
#include <vector>

namespace antipode::linalg {

// LLL-reduce the lattice spanned by the (independent) rows of B, given in
// ambient integer coordinates. Returns a reduced basis of the same lattice with
// the same number of rows, in the same ambient coordinates.
IntMat LLLReduce(const IntMat &B);

// A stronger reduction (LLL, then BKZ for dim >= 32) giving a flat Gram-Schmidt
// profile, so short-vector enumeration explores a small tree. Expensive;
// callers that reduce once and reuse can pass already_reduced=true to the
// probes below.
IntMat StrongReduce(const IntMat &B);

// Numerically enumerate nonzero v in Lattice(B) with Norm2(v) <= radius2,
// returned in ambient integer coordinates and checked exactly. Completeness
// is not certified. If one_per_pair is true, keep only lex-positive vectors.
// If limit > 0,
// the search stops once `limit` vectors have been collected (useful for
// existence checks -- the enumeration tree is otherwise explored in full).
std::vector<IntVec> EnumerateShortVectors(const IntMat &B, const Int &radius2,
                                          bool one_per_pair = false,
                                          size_t limit = 0);

// Streaming variant of EnumerateShortVectors: calls visit(v) for each such
// vector (exact Norm2 recheck included) instead of materializing the list --
// the full minimal shell of P48 is 52.4M vectors, far too many for a
// std::vector<IntVec>. Enumeration stops early when visit returns false.
// Returns true iff the floating-point navigation tree was explored to
// completion (the visitor never stopped it), not a completeness certificate.
bool VisitShortVectors(const IntMat &B, const Int &radius2, bool one_per_pair,
                       const std::function<bool(const IntVec &)> &visit);

// Numerically enumerate nonzero integer y with y^T G y <= radius2, for G a
// symmetric positive-definite integer Gram matrix (k x k). Completeness is
// not certified. Returned as length-k integer
// vectors. Both y and -y appear unless one_per_pair. This is the dual-space
// entry point for the cluster engine: enumerate points of Z^k under the form
// A = adj(K) up to d*beta. The exact quadratic form y^T G y is rechecked on
// every emitted vector (float navigation only prunes the tree).
//
// limit > 0 stops after that many candidate leaves (tree order, not sorted
// by norm; the exact and one_per_pair filters run afterwards, so fewer may
// be returned); node_budget >= 0 bounds the enumeration nodes, with
// *budget_exhausted reporting an early stop. Both exist for lattices whose
// full shell is far too large to materialize (Gamma_72's minimal shell has
// 6.2e9 vectors).
std::vector<IntVec> EnumerateGramVectorsFloat(
    const IntMat &G, const Int &radius2, bool one_per_pair = false,
    size_t limit = 0, long node_budget = -1, bool *budget_exhausted = nullptr);

// Certified, exhaustive counterpart: every nonzero x with x^T G x <= radius2,
// once each (or its lexicographically positive half if one_per_pair).
// Exact rational LDL factors, integer square roots and floor/ceiling divisions
// determine every branch. No floating point, reduction, leaf limit or node
// budget is used. Intended for the small-rank proof computations.
std::vector<IntVec> EnumerateGramVectorsExact(const IntMat &G,
                                              const Int &radius2,
                                              bool one_per_pair = false);

// Gram-space StrongReduce for a lattice given only by its symmetric positive
// definite integer Gram matrix G -- no coordinates (catalogue lattices like
// Gamma_72 come this way). Returns G' = U G U^T with U unimodular (stored in
// *transform if non-null), G' reduced in the StrongReduce sense (LLL, then
// BKZ for rank >= 32).
//
// fplll works on an integer proxy basis: the floating Cholesky factor of G,
// scaled by 2^25 and rounded. The rounding perturbs the proxy's Gram by
// ~2^-25 relative, which can only affect reduction QUALITY, never
// correctness: the transform U is recovered from the proxy exactly (integer
// row coefficients, CHECK |det U| = 1) and applied to the exact G.
IntMat ReduceGramWithTransform(const IntMat &G, IntMat *transform = nullptr);

// True if a nonzero vector of squared norm <= radius2 is found and exactly
// checked. False does not certify absence (the enumeration is numerical).
// Pass already_reduced=true when B is already the output of StrongReduce.
bool HasShortVector(const IntMat &B, const Int &radius2,
                    bool already_reduced = false);

// Result of a node-budgeted short-vector probe.
struct ShortVectorProbe {
  bool found = false; // a nonzero vector of norm <= radius2 was found
  bool budget_exhausted = false; // the search stopped early on the node budget
};

// Searches (Schnorr-Euchner, short vectors first) for a nonzero vector of
// squared norm <= radius2, giving up after node_budget enumeration nodes. If a
// vector exists it is almost always found quickly; `budget_exhausted` without a
// find is strong evidence there is none. Use to distinguish min-4 from min-6
// lattices without the (slow) exhaustive empty-ball proof.
ShortVectorProbe ProbeShortVector(const IntMat &B, const Int &radius2,
                                  long node_budget,
                                  bool already_reduced = false);

// Smallest nonzero squared norm found by floating-point enumeration (the
// returned norm is exact; absence of shorter vectors is not certified here).
Int MinNorm2Enumerated(const IntMat &B);

// The smallest nonzero squared norm attained in Lattice(B), computed with
// fplll's optimized proved shortest-vector solver (BKZ-reduced first), then
// rechecked exactly. Much faster than MinNorm2Enumerated in high dimensions.
Int MinNorm2Svp(const IntMat &B);

} // namespace antipode::linalg
