# Sphere Packings and Kissing Numbers in Dimensions 39, 43, and 45 from the Antipode Construction

The search and verification code behind the
[paper](https://arxiv.org/abs/2607.20359). Every packing here comes from the
antipode construction over a cross-section of an extremal even unimodular
48-dimensional lattice, and every claim is verified in exact arithmetic and
shipped as a machine-checkable certificate.

## Results

**1. Two density records.** Non-lattice packings in dimensions 39 and 43,
improving records that had stood since [Conway–Sloane 1982](https://doi.org/10.2307/2007025) (CS82) *Laminated lattices*, Cor. 8.

| dimension | ambient | k | s | β | det L | center density δ | previous record |
|---|---|---|---|---|---|---|---|
| 43 | P48n, P48m | 5 | 6 | 7/24 | 3072 | 137²¹·⁵ / (2¹¹¹·⁵·3²¹) = 226.517… | 3¹⁹ / 2²²·⁵ = 195.942… |
| 39 | P48p, P48q | 9 | 10 | 2/3 | 61236 | 2³⁹·5 / (3²³·7⁰·⁵) = 11.035… | 3¹⁶ / (2²⁰·⁵·7⁰·⁵) = 10.971… |

**2. The kissing numbers of the CS82 cross-sections.** CS82 Cor. 8 states the
densities of twelve P48p cross-section packings in dimensions 38–47, but
their kissing numbers appear never to have been computed. Reconstructing them
all in closed form and counting exactly shows that in dimensions 42–47 those
decades-old packings give the best kissing numbers before this paper.

**3. A kissing record in dimension 45.** An antipode packing over a
cross-section of P48q and of P48m whose kissing number beats the record,
while its density ties the record.

| dimension | CS82 | new packing |
|---|---|---|
| 42 | 1,541,292 | — |
| 43 | 2,545,056 | — |
| 44 | 4,153,600 | — |
| 45 | 6,702,080 | 7,379,838 |
| 46 | 12,309,600 | — |
| 47 | 23,766,960 | — |

In dimensions 38–41 the 1982 sections fall below the best known kissing number.

Unlike the density, a cross-section's kissing number depends on *how* the
complement sits inside the ambient lattice, not only on its Gram matrix. The
two dimension-45 entries of the family make this concrete: √3A₃ and √3D₃ are
the same lattice, but the two embeddings the corollary's frame provides give
6,687,648 and 6,702,080 contacts.

Everything is verified in exact arithmetic. Lattice reduction,
shortest-vector, and enumeration steps use fplll, but every value fplll
influences is rechecked exactly, so a floating-point result can never produce
a wrong count or density.

## Build

Install [Bazelisk](https://github.com/bazelbuild/bazelisk); the project needs
C++20 (configure your toolchain in `.bazelrc`). 

```sh
bazel build --config=opt //...
bazel test  --config=opt //sphere_packing/...
```

`--config=opt` is effectively mandatory: the math is compute-bound.

## Verify the packings

Certificates are self-contained: each names its ambient lattice, the
cross-section basis, and the antipode cluster. `verify_main` rebuilds the
ambient from its published construction and re-proves every claim (membership,
saturation of the section, S ⊂ M, β, det L, δ², record comparison) in exact
rational arithmetic.

```sh
bazel build --config=opt //sphere_packing/cli/...

# verify our dim-39 and dim-43 packings in the paper.
bazel-bin/sphere_packing/cli/verify_main \
  packings_out/records/dim43-delta226/P48n-081e3830.cert.txtpb \
  packings_out/records/dim39-delta11/P48p-9a9209f9.cert.txtpb

# Build the minimal-shell caches (8 hours each, once per machine; run them in parallel).
bazel-bin/sphere_packing/cli/build_pool_cache_main --ambient=P48p
bazel-bin/sphere_packing/cli/build_pool_cache_main --ambient=P48q
bazel-bin/sphere_packing/cli/build_pool_cache_main --ambient=P48m
bazel-bin/sphere_packing/cli/build_pool_cache_main --ambient=P48n

# verify the CS82 Cor. 8 packings and our dim-45 packing in the paper.
bazel-bin/sphere_packing/cli/verify_main --check_kissing \
  packings_out/reproductions/cs82cor8/*.cert.txtpb \
  packings_out/records/dim45-kissing7379838/P48m-d914e7d8.cert.txtpb
```

Two more tools read a certificate:

- `describe_cert_main <cert.txtpb>` prints everything needed to re-derive the
  claim by hand: ambient parameters (n, μ, Gram G), the section Gram with
  det K = det L, the embedding witness K = T G Tᵀ with the content of T that
  certifies saturation, the cluster distances, the factored δ², and a basis
  and Gram of L with coset representatives — enough to rebuild
  A(S) = ∪ᵢ (Zˡ + cᵢ) from the printout. The matrices in the paper are its
  output.
- `kissing_scan_main <cert.txtpb>` reports exact per-sphere contact counts,
  per translate and per S-pair, from one sweep of the minimal shell.

## Reproduce the results

**Dimensions 39 and 43 (density records).** The dimension-43 packing came from
simulated annealing over 5-tuples of ambient minimal vectors: each tuple is
completed to the saturated section K = Λ∩U it spans, LLL-reduced, scored by
`simplex_score` (an exact δ² lower bound over near-simplex clusters of the
dual), and the best sections are re-scored exhaustively by `cluster_engine`
(all short dual points + max-clique). Independent runs over P48n and P48m
converged to the same det-3072 section.

```sh
bazel-bin/sphere_packing/cli/section_search_main --ambient=P48n --ks=5 --pool_cap_per_shell=100000000
bazel-bin/sphere_packing/cli/section_search_main --ambient=P48m --ks=5 --pool_cap_per_shell=100000000
```

The dimension-39 packing needed no new section: the cluster pass over the CS82
S₉ section itself finds the ten-point cluster. This runs in seconds.

```sh
bazel-bin/sphere_packing/cli/section_cluster_main --ambient=P48p --target=S9
bazel-bin/sphere_packing/cli/section_cluster_main --ambient=P48p --target=S9 --realize
bazel-bin/sphere_packing/cli/section_cluster_main --ambient=P48q --target=S9 --realize
```

Each writes one certificate into `packings_out/runs/` (gitignored scratch),
named `<ambient>-<hash>` after its own contents. The copies backing the paper
were promoted by hand into `packings_out/records/dim39-delta11/`; the
dimension-39 one the appendix prints is `P48p-9a9209f9`, the closed-form
ls71-frame section that needs no search at all.

```sh
```

**The CS82 Cor. 8 packings and its kissing numbers.** `cs82_cor8_main` rebuilds all
twelve packings (dimensions 47 down to 38, with two classes in dimensions 41
and 45), checks each against the corollary's exact density, counts its kissing
number in one sweep of the minimal shell, and writes certificates to
`packings_out/reproductions/cs82cor8/`.

```sh
bazel-bin/sphere_packing/cli/cs82_cor8_main
```

The complements are built directly in the corollary's own coordinate frame:
this repository's P48p is the Leech–Sloane 1971 construction that Cor. 8 cites
for its frame, so the corollary's generators exist verbatim here and no search
is involved.

**The dimension-45 kissing record.** The same section search as for dimension 43,
with `--kissing`, which ranks kept candidates by their exact kissing numbers
and certifies any that beat the tabulated record.

```sh
bazel-bin/sphere_packing/cli/section_search_main --ambient=P48m --ks=3 --pool_cap_per_shell=100000000 --top_keep=64 --kissing
bazel-bin/sphere_packing/cli/section_search_main --ambient=P48q --ks=3 --pool_cap_per_shell=100000000 --top_keep=64 --kissing
```

Independent runs over P48q and P48m reach the same kissing number; both
certificates are in `packings_out/records/dim45-kissing7379838/`
(`P48m-d914e7d8` and `P48q-a9e4f1a3`).

## Minimal norms

P48p/P48q's minimal norm 6 rests on fast exact checks (even + unimodular, no
norm-2 vector, a norm-6 witness, and identifying the minimal-norm-4 sibling
neighbour) together with Conway–Sloane; the manual test
`//sphere_packing/lattices:p48pq_prove_test` upgrades this to a full self-contained
proof. P48n/P48m rest on the Nebe–Sloane catalogue plus the manual BKZ-40
probe `//sphere_packing/lattices:p48nm_probe_test`.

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
| `linalg/linalg` | exact linear algebra on FLINT: `fmpz_mat_det`, canonical HNF, full integer kernel (HNF transform), adjugate, rational inverse, integer linear solve |
| `linalg/lattice_ops` | fplll wrappers (LLL/BKZ/SVP) + exact Fincke–Pohst enumeration |
| `linalg/saturation` | Λ ∩ span(tuple): the saturation that makes `K = Λ∩U` exact, plus the content check |
| `lattices/golay` | binary [24,12,8] Golay code (self-dual, 759 octads) |
| `lattices/ternary_codes` | self-dual ternary [48,24,15] codes: Pless symmetry, extended QR |
| `lattices/leech` | Leech lattice Λ₂₄ from its defining congruences; 196560 minimal vectors (the fast test ambient) |
| `lattices/p48pq` | P48p/P48q as the min-6 even neighbour of Construction-A₃(C) |
| `lattices/p48nm` | P48n (catalogue entry CQ48a) and P48m (Nebe 2014), the other two known extremal even unimodular 48-dim lattices: catalogue Grams embedded as source, coordinatized through orthogonal frames (scale 96); `B·Bᵀ = 96·G` re-verified exactly on every build |
| `lattices/ambients` | named ambient lattices (Leech/P48p/P48q/P48n/P48m), built once per process and cached; `AmbientGramHash`, the identity every certificate is written against |
| `core/packing` | Theorem 1: `PackingSpec` in, verified `Packing` out (det L, saturated K, S ⊂ M, δ²); kissing numbers live in `search/contacts` |
| `core/realize_section` | realize a prescribed Gram matrix from a pool of lattice vectors (saturated section) |
| `core/section_spec` | dual basis of M = K*, S-points from cluster coordinates, the bare s = 1 spec |
| `core/leech_packings` | the published Leech packings V20 and V22 |
| `core/cs96_sections` | Conway–Sloane 1996, dims 47–44 |
| `core/chlww25_sections` | Chen et al. (arXiv:2505.02394), Leech dims 23–19 and P48p dims 47/45/44 |
| `core/cs82_cor8` | the twelve 1982 Cor. 8 sections in closed form, plus the complement chain and floor targets |
| `core/certificate` | self-contained re-verifiable packing certificates (`*.cert.txtpb`) |
| `search/cluster_engine` | the general-S maximizer: adjugate dual, realized-β sweep, Tomita max-clique, exact δ² scoring |
| `search/contacts` | exact per-sphere contact counts against a complete minimal shell |
| `search/shell_pool` | packed-int8 pools of ambient vectors in norm shells; deep shells sampled as minimal-vector pair sums; complete shells count-CHECKed against the known kissing number and disk-cached |
| `search/simplex_score` | fast navigation-time scorer for the simplex shape S = {0} ∪ dual unimodular basis; returns an exact δ² lower bound; final re-scores still go through `cluster_engine` |
| `search/section_search` | parallel simulated-annealing / basin-hopping chains over k-tuples: saturate (`SaturateRowSpan`), LLL-reduce, memoized exact engine score, exact top-list re-scored at full beta cap |
| `cli/section_search_main` | the stochastic search; found the dim-43 and dim-45 packings |
| `cli/section_cluster_main` | antipode-cluster pass over a prescribed complement section (closed-form or pool-realized); found the dim-39 packing |
| `cli/cs82_cor8_main` | rebuilds the twelve 1982 Cor. 8 packings and counts their kissing numbers |
| `cli/verify_main` | independent certificate verifier: rebuilds the ambient, re-verifies everything |
| `cli/kissing_scan_main` | exact per-sphere contact counts of a certified packing (one minimal-shell sweep) |
| `cli/describe_cert_main` | prints a certificate's exact paper-facing data, self-contained (ambient G/μ, section Gram, det K = det L, saturation witness, cluster, factored δ²) |
| `cli/build_pool_cache_main` | enumerates an ambient's complete minimal shell into the disk cache (hours, once per machine); the only binary that writes it |

## Citation

```bibtex
@misc{sun2026spherepackingskissingnumbers,
      title={Sphere Packings and Kissing Numbers in Dimensions 39, 43, and 45 from the Antipode Construction}, 
      author={Xiaoming Sun and Chengu Wang},
      year={2026},
      eprint={2607.20359},
      archivePrefix={arXiv},
      primaryClass={math.MG},
      url={https://arxiv.org/abs/2607.20359}, 
}
```
