# Optimal Extensions of Cross-Sections: Sphere Packings in Dimensions 38 to 43

The search and verification code behind the [paper](https://arxiv.org/abs/2607.20359).
Every packing here is an antipode packing over a cross-section of an extremal
even unimodular 48-dimensional lattice, and every packing ships as a
machine-checkable certificate. The verification uses exact arithmetic and
the stated literature inputs for the ambient lattices.

## Results

**Density records in dimensions 38–43** (CS82 = [Conway–Sloane 1982,
*Laminated lattices*](https://doi.org/10.2307/2007025), Cor. 8):

| dim | previous construction | previous δ | construction in this paper | lattice in this paper? | δ in this paper |
|---|---|---|---|---|---|
| 38 | lattice D₃₈ (Conway–Sloane 1999) | 2³ = 8 | complement of K₁₀ | yes | 3¹⁵·⁵ / (2¹⁹·5) = 9.48… |
| 39 | cross-section (CS82) | 3¹⁶ / (2²⁰·⁵·7⁰·⁵) = 10.97… | complement of K₉ | yes | 3¹⁶ / (2²⁰·5⁰·⁵) = 18.35… |
| 40 | cross-section (CS82) | 3¹⁷ / 2²²·⁵ = 21.77… | complement of √3E₈ | yes | 3¹⁶ / 2²⁰ = 41.05… |
| 41 | cross-section (CS82) | 3¹⁷ / 2²¹·⁵ = 43.54… | complement of √3E₇ | yes | 3¹⁷ / 2²¹ = 61.57… |
| 42 | cross-section (CS82) | 3¹⁸ / 2²² = 92.36… | complement of √3E₆ | yes | 3¹⁷·⁵ / 2²¹ = 106.65… |
| 43 | cross-section (CS82) | 3¹⁹ / 2²²·⁵ = 195.94… | 6 translates over a rank-5 section (s = 6, β = 7/24, det K = 3072) | no | 137²¹·⁵ / (2¹¹¹·⁵·3²¹) = 226.51… |

**Kissing numbers.** We are not aware of previously published kissing counts
for the twelve CS82 cross-section packings (dimensions 38–47). We reconstruct
them in closed form and compute their kissing numbers exactly, exceeding the
previously tabulated bounds in dimensions 42–47. The chain does better still
in dimensions 40–42. In dimension 45 we realize
[Chen et al.'s section and simplex parameters](https://arxiv.org/html/2505.02394v1#S3.SS6)
in P48m and P48q: s = 4 translates over 2√2A₃\*, β = 1/4. These embeddings
retain their density and improve the tabulated kissing bound.

| dim | previously tabulated | CS82 | this paper |
|---|---|---|---|
| 40 | 1,064,368 | 578,368 | **1,092,000** |
| 41 | 1,170,384 | 922,664 | **1,324,472** |
| 42 | 1,250,676 | 1,541,292 | **1,792,386** |
| 43 | 1,745,692 | **2,545,056** | |
| 44 | 2,948,552 | **4,153,600** | |
| 45 | 3,047,160 | 6,702,080 | **7,379,838** |
| 46 | 5,318,060 | **12,309,600** | |
| 47 | 9,741,412 | **23,766,960** | |

Searches use lattice reduction and floating-point enumeration. Exact leaf
checks certify the vectors they find, but do not certify completeness.
The paper's glue radii and bounded cluster optima use rational enumeration
with exact integer branch bounds; kissing counts use independently validated
complete shells. See [the verification commands and guarantees](paper/verification/README.md).

## Certificates

`packings_out/records/` holds this repository's packings, `packings_out/reproductions/`
the CS82 packings recomputed here. Each `X.cert.txtpb` names its ambient, the
section basis in ambient coordinates and the cluster, and has a human-readable
`X.cert.txt` companion (from `describe_cert_main`; the matrices in the paper's
appendix are copied from these).

| bucket | packings | ambients |
|---|---|---|
| `records/dim42-delta106/`, `dim41-delta61/`, `dim40-delta41/` | complements of √3E₆, √3E₇, √3E₈ | P48p, P48q, P48n |
| `records/dim39-delta18/`, `dim38-delta9/` | complements of K₉, K₁₀ | P48p, P48q, P48n |
| `records/dim43-delta226/` | the six-translate cluster (14 certificates) | P48n, P48m |
| `records/dim45-kissing7379838/` | the kissing-number record | P48m, P48q |
| `reproductions/cs82cor8/` | the twelve CS82 Cor. 8 packings, named `P48p-cor8-<section>-dim<l>` | P48p |

The ones the paper's appendix prints are `P48p-e6f899b4`, `P48p-28a12f16`,
`P48p-6a1733b0`, `P48p-adc3124f`, `P48p-a17f250f`, `P48m-1f02996f` and
`P48m-d914e7d8`. Certificate names are hashes of their content
(`<ambient>-<hash>`), so two runs that find the same packing write the same file.

## Build

Install [Bazelisk](https://github.com/bazelbuild/bazelisk); the project needs
C++20 (configure your toolchain in `.bazelrc`). All dependencies (GMP, MPFR,
FLINT, fplll) are built from source.

```sh
bazel build --config=opt //...
bazel test  --config=opt //sphere_packing/...
```

`--config=opt` is effectively mandatory: the math is compute-bound.

## Verify the packings

`verify_main` rebuilds the ambient from its published construction and
checks the certificate identities (membership, saturation of the section,
S ⊂ K\*, β, det L = det K, δ², the δ² record comparison and, with
`--kissing`, the kissing record comparison) in exact rational arithmetic;
`--kissing` validates the cached shell's exact norms, lattice membership and
distinctness, then recounts the kissing number. Completeness follows from
the published minimum and shell size. The membership checks run in multi-threads,  
and sorting and contact counting are serial.

```sh
bazel build --config=opt //sphere_packing/cli/...

# The six density records (dims 42, 41, 40, 39, 38, 43).
bazel-bin/sphere_packing/cli/verify_main \
  packings_out/records/dim42-delta106/P48p-e6f899b4.cert.txtpb \
  packings_out/records/dim41-delta61/P48p-28a12f16.cert.txtpb \
  packings_out/records/dim40-delta41/P48p-6a1733b0.cert.txtpb \
  packings_out/records/dim39-delta18/P48p-adc3124f.cert.txtpb \
  packings_out/records/dim38-delta9/P48p-a17f250f.cert.txtpb \
  packings_out/records/dim43-delta226/P48m-1f02996f.cert.txtpb

# Minimal-shell caches: 8 hours each, once per machine; run them in parallel.
bazel-bin/sphere_packing/cli/build_pool_cache_main --ambient=P48p
bazel-bin/sphere_packing/cli/build_pool_cache_main --ambient=P48q
bazel-bin/sphere_packing/cli/build_pool_cache_main --ambient=P48n
bazel-bin/sphere_packing/cli/build_pool_cache_main --ambient=P48m

# Kissing numbers: the chain, the CS82 packings and the dimension-45 record.
bazel-bin/sphere_packing/cli/verify_main --kissing \
  packings_out/records/dim4[0-2]-*/*.cert.txtpb \
  packings_out/reproductions/cs82cor8/*.cert.txtpb \
  packings_out/records/dim45-kissing7379838/*.cert.txtpb
```

Two more tools read a certificate:

- `describe_cert_main <cert.txtpb>` prints everything needed to re-derive the
  claim by hand: ambient parameters (n, μ, Gram G), the section Gram with
  det K = det L, the embedding witness K = T G Tᵀ with the content of T that
  certifies saturation, the cluster distances, the factored δ², and a basis
  and Gram of L with coset representatives.
- `kissing_scan_main <cert.txtpb>` reports exact per-sphere contact counts,
  per translate and per S-pair, from one sweep of the minimal shell.

## Reproduce the results

**The head of the chain (dimensions 42, 41, 40).** No search: `chain_main`
realizes Nebe's order-3 automorphism σ of P48p in closed form (the PSL₂(23)
element x ↦ −1/(x+1) of the Pless symmetry code, as a signed coordinate
permutation), computes its fixed lattice exactly, identifies it as
√3(E₈⊥E₈) (det 3¹⁶, 480 roots in two orthogonal E₈ systems), and cuts
√3E₆ ⊂ √3E₇ ⊂ √3E₈ from the simple roots of one E₈. It re-verifies each
packing, checks the chain's determinants, re-runs the uncapped β ≤ 1 cluster
search over each dual (which returns s = 1), counts kissing numbers, and
writes certificates to `packings_out/runs/`. `--ambient=P48q` does the same
with the PSL₂(47) element of the extended quadratic-residue code, and
`--ambient=P48n` with an order-3 element of Aut(P48n) = SL₂(13)∘SL₂(5) from
the Nebe–Sloane catalogue; P48m has no such section (its order-3 automorphisms
appear to be fixed-point free — an uncertified computation nothing depends on).

```sh
bazel-bin/sphere_packing/cli/chain_main
bazel-bin/sphere_packing/cli/chain_main --ambient=P48q
bazel-bin/sphere_packing/cli/chain_main --ambient=P48n
```

**K₉ and K₁₀ (dimensions 39, 38).** `section_extension_main` sweeps the
complete minimal shell once, classifies each minimal vector by its exact
projection onto span(√3E₈), and ranks extensions √3E₈ + Zv₁ + … by the exact
Schur-complement determinant det(K + Zv) = det K · |π_V(v)|²: a minimal
vector v with E₈-component e/√3 gives det K = 3⁸·(6 − |e|²/3), so the
*largest* E₈-component, |e|² = 8, gives the *smallest* determinant. It
saturates and re-verifies the best of each rank and writes certificates to
`packings_out/runs/`.

```sh
bazel-bin/sphere_packing/cli/section_extension_main --ambient=P48p --base=E8
bazel-bin/sphere_packing/cli/section_extension_main --ambient=P48q --base=E8
bazel-bin/sphere_packing/cli/section_extension_main --ambient=P48n --base=E8
```

Other bases (`--base=E7|E6|D5|…`) all either route through √3E₈ or give
strictly larger determinants at every rank. (`--ambient=Leech --base=E8`
runs the same search over Λ₂₄ from its octad √2E₈ and reproduces the
laminated lattices Λ₁₅, Λ₁₄ exactly.)

**Optimality of every step.** `section_covering_main <cert>` computes
ρ²_glue(K) of a certified section exactly, by enumerating all det K classes
of K\*/K, and prints the floor det K · (6 − ρ²_glue) on every rank-(k+1)
extension — the table above. Its rational enumeration uses integer square
roots and floor/ceiling divisions for complete branch bounds.
`section_cluster_main --beta_cap=1 <cert>` certifies the bounded cluster
optimum with that same enumerator and an uncapped maximum-clique search.
`section_dual_main <cert>` is a numerical shortest-vector cross-check in the
dual of the complement. It finds a vector of squared norm 10/3 for √3E₈;
the exact glue bound and an attaining extension prove that this is the minimum.

```sh
for c in packings_out/records/dim4[0-2]-*/P48p-*.cert.txtpb \
         packings_out/records/dim3[89]-*/P48p-*.cert.txtpb; do
  bazel-bin/sphere_packing/cli/section_covering_main $c
done
bazel-bin/sphere_packing/cli/section_dual_main packings_out/records/dim40-delta41/P48p-6a1733b0.cert.txtpb
```

**Dimension 43.** Simulated annealing over 5-tuples of ambient minimal
vectors: each tuple is completed to the saturated section it spans,
LLL-reduced, and scored by `simplex_score` (an exact δ² lower bound over
near-simplex clusters of the dual); the best sections are re-scored
by `cluster_engine` (numerically enumerated short dual points, then a maximum clique
over admissible pairs for every realizable diameter β). Certificates land in
`packings_out/runs/`; the copies backing the paper were promoted by hand into
`packings_out/records/dim43-delta226/`.

```sh
bazel-bin/sphere_packing/cli/section_search_main --ambient=P48n --ks=5 --pool_cap_per_shell=100000000
bazel-bin/sphere_packing/cli/section_search_main --ambient=P48m --ks=5 --pool_cap_per_shell=100000000
```

**The CS82 Cor. 8 packings and their kissing numbers.** `cs82_cor8_main`
builds all twelve (dimensions 47 down to 38, two each in dimensions 45 and
41) directly in the corollary's own coordinate frame — this repository's P48p
is the Leech–Sloane 1971 construction the corollary cites, so its generators
exist verbatim and no search is involved — checks each against the
corollary's exact density, counts its kissing number, and writes certificates
to `packings_out/reproductions/cs82cor8/`.

```sh
bazel-bin/sphere_packing/cli/cs82_cor8_main
```

**Dimension 45.** The section isometry type and four-point simplex parameters
come from Chen et al.'s construction in P48p. Their paper supplies Gram data
without embedding coordinates or a kissing count; the counts here are for
our explicit P48m and P48q embeddings. We use the dimension-43 section search
with `--kissing` to rank candidates by their exact kissing numbers and
certify improvements over the tabulated bound. Independent runs over P48m and
P48q reach the same 7,379,838; both certificates are in
`packings_out/records/dim45-kissing7379838/`.

```sh
bazel-bin/sphere_packing/cli/section_search_main --ambient=P48m --ks=3 --pool_cap_per_shell=100000000 --top_keep=64 --kissing
bazel-bin/sphere_packing/cli/section_search_main --ambient=P48q --ks=3 --pool_cap_per_shell=100000000 --top_keep=64 --kissing
```

## Minimal norms

The minimum 6 of P48p/P48q is a literature input from their published
constructions; P48n/P48m use the Nebe–Sloane catalogue. Exact evenness,
unimodularity and norm-6 witnesses are checked computationally. Numerical
short-vector probes are cross-checks, not independent nonexistence proofs.
The certificate verifier does not re-prove the P48 ambient minimum.

## Source layout (`sphere_packing/`)

Six Bazel packages; dependencies point strictly downward (enforced with
package `visibility`). `core` and `search` are parallel branches on `lattices`
rather than a stack — no library in `search/` depends on `core/`:

    base → linalg → lattices ─┬── core   ─┬→ cli
                              └── search ─┘

Each package is its own namespace (`antipode::linalg`, `antipode::lattices`,
…), so a cross-layer call names its layer. The exact-arithmetic vocabulary
(`Int`, `Rat`, `IntVec`, `RatVec`, `IntMat`, `RatMat`, `Factored`) is
re-exported into the root `antipode` namespace, and is the only thing there.

| file | contents |
|---|---|
| `base/exact` | FLINT-backed `Int`/`Rat` (fmpz/fmpq wrappers) and `IntMat`/`RatMat`/`IntVec`/`RatVec`; factored-rational for δ display |
| `base/published_records` | exact best-known center densities and kissing numbers (the records to beat); no fallback for untabulated dims |
| `linalg/linalg` | exact linear algebra on FLINT: `fmpz_mat_det`, canonical HNF, full integer kernel (HNF transform), adjugate, rational inverse, integer linear solve, fixed sublattice of an automorphism |
| `linalg/lattice_ops` | fplll wrappers; fast numerical enumeration with exact leaf checks; separate rational Fincke–Pohst enumeration for proofs |
| `linalg/saturation` | Λ ∩ span(tuple): the saturation that makes `K = Λ∩U` exact, plus the content check |
| `lattices/golay` | binary [24,12,8] Golay code (self-dual, 759 octads) |
| `lattices/ternary_codes` | self-dual ternary [48,24,15] codes: Pless symmetry, extended QR; their PSL₂(23) / PSL₂(47) monomial automorphisms (the order-3 seed of the chain), with the signs solved from the code |
| `lattices/leech` | Leech lattice Λ₂₄ from its defining congruences; 196560 minimal vectors (the fast test ambient) |
| `lattices/p48pq` | P48p/P48q as the min-6 even neighbour of Construction-A₃(C) |
| `lattices/p48nm` | P48n (catalogue entry CQ48a) and P48m (Nebe 2014), the other two known extremal even unimodular 48-dim lattices: catalogue Grams embedded as source, coordinatized through orthogonal frames (scale 96); `B·Bᵀ = 96·G` re-verified exactly on every build |
| `lattices/ambients` | named ambient lattices (Leech/P48p/P48q/P48n/P48m), built once per process and cached; `AmbientGramHash`, the identity every certificate is written against |
| `core/packing` | the antipode construction: `PackingSpec` in, verified `Packing` out (det L, saturated K, S ⊂ K\*, δ²); kissing numbers live in `search/contacts` |
| `core/realize_section` | realize a prescribed Gram matrix from a pool of lattice vectors (saturated section) |
| `core/section_spec` | dual basis of K\*, S-points from cluster coordinates, the bare s = 1 spec |
| `core/leech_packings` | the published Leech packings V20 and V22 |
| `core/cs96_sections` | Conway–Sloane 1996, dims 47–44 |
| `core/chlww25_sections` | Chen et al. (arXiv:2505.02394), Leech dims 23–19 and P48p dims 47/45/44 |
| `core/cs82_cor8` | the twelve 1982 Cor. 8 sections in closed form, plus the complement chain |
| `core/chain_sections` | the chain's seed √3(E₈⊥E₈) and its sections √3E₆ ⊂ √3E₇ ⊂ √3E₈ as row prefixes of one matrix, the determinant table for k = 6…10 and the nesting check |
| `core/certificate` | self-contained re-verifiable packing certificates (`*.cert.txtpb`) |
| `search/cluster_engine` | the general-S maximizer: adjugate dual, realized-β sweep, Tomita max-clique, exact δ² scoring |
| `search/contacts` | exact per-sphere contact counts against a complete minimal shell |
| `search/shell_pool` | packed-int8 pools of ambient vectors in norm shells; deep shells sampled as minimal-vector pair sums; complete shells count-CHECKed against the known kissing number and disk-cached |
| `search/simplex_score` | fast navigation-time scorer for the simplex shape S = {0} ∪ dual unimodular basis; returns an exact δ² lower bound; final re-scores still go through `cluster_engine` |
| `search/section_search` | parallel simulated-annealing / basin-hopping chains over k-tuples: saturate (`SaturateRowSpan`), LLL-reduce, memoized exact engine score, exact top-list re-scored at full beta cap |
| `cli/emit_packing` | the certification tail every packing-producing binary shares: one batched minimal-shell sweep for kissing numbers, then a hash-named certificate. In `cli` because it spans `core` and `search` |
| `cli/section_search_main` | the stochastic search; found the dimension-43 and dimension-45 packings |
| `cli/cs82_cor8_main` | rebuilds the twelve 1982 Cor. 8 packings and counts their kissing numbers |
| `cli/chain_main` | builds the head √3E₆ ⊂ √3E₇ ⊂ √3E₈ of the chain (dims 42, 41, 40) in P48p, P48q or P48n, checks the determinants, re-runs the uncapped β ≤ 1 cluster pass and counts kissing numbers |
| `cli/section_extension_main` | the section-extension search: minimal-shell sweep by projection onto a closed-form base (`--base=E8|E7|E6|…`), Schur-ranked extensions up to rank 14, exact verification; found K₉ and K₁₀. `--ambient=Leech` runs the same search over Λ₂₄ from its octad √2E₈ |
| `cli/section_covering_main` | the glue radius ρ²_glue(K) from the classes of K\*/K: the unconditional floor det K·(μ − ρ²_glue) on every one-vector extension, proving each step of the chain optimal |
| `cli/section_cluster_main` | certifies a section's bounded cluster optimum with exact enumeration and uncapped clique search |
| `cli/section_dual_main` | numerical shortest-vector cross-check in the complementary dual; norms are exact, completeness is not certified |
| `cli/verify_main` | checks certificate identities with the stated ambient inputs; `--kissing` validates the complete shell and recounts contacts |
| `cli/kissing_scan_main` | exact per-sphere contact counts of a certified packing (one minimal-shell sweep) |
| `cli/describe_cert_main` | prints a certificate's exact paper-facing data, self-contained (ambient G/μ, section Gram, det K = det L, saturation witness, cluster, factored δ²) |
| `cli/build_pool_cache_main` | enumerates an ambient's complete minimal shell into the disk cache (hours, once per machine); the only binary that writes it |

## Citation

```bibtex
@misc{dorofeev2026optimal,
  title  = {Optimal Extensions of Cross-Sections: Sphere Packings in Dimensions 38 to 43},
  author = {Ivan Dorofeev and Xiaoming Sun and Chengu Wang},
  year   = {2026},
  note   = {Preprint. Code and certificates: \url{https://github.com/wcgbg/sphere-packing}},
}
```
