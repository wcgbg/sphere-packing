# Sphere Packing in Dimensions 39 and 43 from the Antipode Construction

The search and verification code behind the [paper](https://arxiv.org/abs/2607.20359): non-lattice packings
from the antipode construction over cross-sections of the extremal even
unimodular 48-dimensional lattices, beating the density records that had stood
since Conway–Sloane 1982 (*Laminated lattices*, Cor. 8), plus a new best known
kissing number in dimension 43.

| packing | ambient(s) | k | s | β | det L | center density δ | previous record |
|---|---|---|---|---|---|---|---|
| dim 43 | P48n, P48m | 5 | 6 | 7/24 | 3072 | 137²¹·⁵ / (2¹¹¹·⁵·3²¹) = 226.517... | 3¹⁹ / 2²²·⁵ = 195.942... |
| dim 39 | P48p, P48q | 9 | 10 | 2/3 | 61236 | 2³⁹·5 / (3²³·7⁰·⁵) = 11.035... | 3¹⁶ / (2²⁰·⁵·7⁰·⁵) = 10.971... |

The dim-43 packing [`P48n-sa-dim43-0.cert.txtpb`](packings_out/candidates/dim43-delta226/P48n-sa-dim43-0.cert.txtpb) 
also has kissing number **2,060,399**, beating the best previously known kissing number 1,745,692 in dimension 43.

Everything is verified in exact arithmetic. Lattice
reduction, shortest-vector and enumeration steps use fplll, but every value fplll influences is rechecked exactly, so a
floating-point result can never produce a wrong count or density.

## Build

We use Bazel (via Bazelisk) to build the project. First, install Bazelisk from `https://github.com/bazelbuild/bazelisk`.

This project requires C++20. Configure your C++ toolchain in `.bazelrc`.

To build and run unit tests:
```sh
bazel build --config=opt //...
bazel test --config=opt //antipode/...
```

## Verify

```sh
# build CLI tools
bazel build --config=opt //antipode/cli/...
# verification
bazel-bin/antipode/cli/verify_main \
  packings_out/candidates/dim43-delta226/*.cert.txtpb \
  packings_out/candidates/dim39/*.cert.txtpb
# paper-facing exact data
bazel-bin/antipode/cli/describe_cert_main <cert.txtpb>  
# exact kissing numbers
bazel-bin/antipode/cli/kissing_scan_main <cert.txtpb>   
```

`verify_main` rebuilds each certificate's ambient lattice from its published
construction and re-proves every claim (membership, saturation of the section,
S ⊂ M, β, det L, δ², record comparison) in exact rational arithmetic.

`describe_cert_main` prints everything a third party needs to re-derive the
claim by hand: the ambient parameters (n, μ, actual Gram G), the section Gram
with det K and det L, the embedding witness K = T G Tᵀ with the content of T
that certifies saturation, the cluster distances, the factored δ², the simplex
presentation when the cluster is a dual basis, and a basis and Gram of L with
the coset representatives t<sub>i</sub>, enough to rebuild
A(S) = ∪ᵢ (Zˡ + cᵢ) from the printout. The matrices in the paper are its
output.

`kissing_scan_main` computes exact
per-sphere contact counts by one sweep of the ambient's complete
52,416,000-vector minimal shell.

`sa_search_main` always pools the complete minimal shell: for P48 that
is 52.4M vectors (2.5 GB packed int8), streamed out of the enumeration,
count-CHECKed against the known kissing number 52,416,000, and cached on
disk (`--pool_cache_dir`, default `packings_out/pool_cache/`) so the
hours-long enumeration runs once per machine.

P48p/P48q's minimal norm 6 rests on fast exact checks (even + unimodular, no
norm-2 vector, a norm-6 witness, and identifying the minimal-norm-4 sibling
neighbour) together with Conway–Sloane; the manual test
`//antipode/lattices:p48pq_prove_test` upgrades this to a full self-contained
proof. P48n/P48m rest on the Nebe–Sloane catalogue plus the manual BKZ-40
probe `//antipode/lattices:p48nm_probe_test`.

## Find the sphere packings

**Dimension 43**: simulated annealing over 5-tuples of ambient lattice
vectors (`sa_search_main`): each proposed tuple is completed to the saturated
section K = Λ∩U it spans, LLL-reduced, and scored by `simplex_score` (an exact
δ² lower bound over near-simplex clusters of the dual); top sections are
re-scored exhaustively by `cluster_engine` (all short dual points + max-clique)
and certified. Independent runs over P48n and P48m converged to the same
det-3072 section:

```sh
bazel build --config=opt //antipode/cli:sa_search_main

bazel-bin/antipode/cli/sa_search_main --ambient=P48n --ks=5 --pool_cap_per_shell=100000000
```

**Dimension 39**: the Conway–Sloane 1982 Cor. 8 complement Grams
(`antipode/targets/p48/cor8_*.grams.txt`, validated by `targets_test`) are
realized as saturated sections of P48p/P48q by a depth-first search over a
pool of minimal vectors (`realize_gram_main`, via `gram_search`); the routine
`MaximizeCluster` pass over the realized S₉ section found the record-beating
s = 10 antipode cluster:

```sh
bazel build --config=opt //antipode/cli:realize_gram_main

bazel-bin/antipode/cli/realize_gram_main --ambient=P48p --target=antipode/targets/p48/cor8_s9.grams.txt
```

Certificates in both dimensions are in `packings_out/candidates/`, where the two packings in the paper are 
[`P48n-sa-dim43-0.cert.txt`](packings_out/candidates/dim43-delta226/P48n-sa-dim43-0.cert.txt) and 
[`P48p-sec-dim39-k9-0.cert.txt`](packings_out/candidates/dim39/P48p-sec-dim39-k9-0.cert.txt).

## Source layout (`antipode/`)

Six layered Bazel packages; dependencies point strictly downward (enforced
with package `visibility`). Namespaces: `antipode` for the math core (L0–L3)
and `antipode::search` for the search half (L4).

| file | contents |
|---|---|
| `base/exact` | FLINT-backed `Int`/`Rat` (fmpz/fmpq wrappers) and `IntMat`/`RatMat`/`IntVec`/`RatVec`; factored-rational for δ display |
| `base/prev_results` | exact best-known center densities (the records to beat); no fallback for untabulated dims |
| `linalg/linalg` | exact linear algebra on FLINT: `fmpz_mat_det`, canonical HNF, full integer kernel (HNF transform), adjugate, rational inverse, integer linear solve |
| `linalg/lattice_ops` | fplll wrappers (LLL/BKZ/SVP) + exact Fincke–Pohst enumeration |
| `lattices/golay` | binary [24,12,8] Golay code (self-dual, 759 octads) |
| `lattices/ternary_codes` | self-dual ternary [48,24,15] codes: Pless symmetry, extended QR |
| `lattices/leech` | Leech lattice Λ₂₄ from its defining congruences; 196560 minimal vectors (the fast test ambient) |
| `lattices/p48pq` | P48p/P48q as the min-6 even neighbour of Construction-A₃(C) |
| `lattices/p48nm` | P48n (catalogue entry CQ48a) and P48m (Nebe 2014), the other two known extremal even unimodular 48-dim lattices: catalogue Grams embedded as source, coordinatized through orthogonal frames (scale 96); `B·Bᵀ = 96·G` re-verified exactly on every build |
| `lattices/ambients` | named ambient lattices (Leech/P48p/P48q/P48n/P48m), built once per process and cached |
| `core/antipode` | generic construction verifier (det L, saturated K, S ⊂ M, δ², kissing) |
| `core/gram_search` | realize a prescribed Gram matrix from a pool of lattice vectors (saturated section) |
| `core/constructions` | shared construction builders and section fixtures |
| `core/certificate` | self-contained re-verifiable packing certificates (`*.cert.txtpb`) |
| `search/cluster_engine` | the general-S maximizer: adjugate dual, realized-β sweep, Tomita max-clique, exact δ² scoring |
| `search/pools` | packed-int8 pools of ambient vectors in norm shells; deep shells sampled as minimal-vector pair sums; complete shells count-CHECKed against the known kissing number and disk-cached |
| `search/simplex_score` | fast navigation-time scorer for the simplex shape S = {0} ∪ dual unimodular basis; returns an exact δ² lower bound; final re-scores still go through `cluster_engine` |
| `search/sa_search` | parallel SA / basin-hopping chains over k-tuples: saturate (`SaturateRowSpan`), LLL-reduce, memoized exact engine score, exact top-list re-scored at full beta cap |
| `targets/` | the Cor. 8 complement Gram files (dims 39–43 record sections) + the SA-found dim-43 section, validated by `targets_test` |
| `cli/sa_search_main` | the stochastic search; found the dim-43 packing |
| `cli/realize_gram_main` | realize prescribed section Grams in an ambient; found the dim-39 packing |
| `cli/verify_main` | independent certificate verifier: rebuilds the ambient, re-verifies everything |
| `cli/kissing_scan_main` | exact per-sphere contact counts of a certified packing (one minimal-shell sweep) |
| `cli/describe_cert_main` | prints a certificate's exact paper-facing data, self-contained (ambient G/μ, section Gram, det K = det L, saturation witness, cluster, factored δ²) |


## Citation

```bibtex
@misc{sun2026spherepackingdimensions39,
      title={Sphere Packing in Dimensions 39 and 43 from the Antipode Construction}, 
      author={Xiaoming Sun and Chengu Wang},
      year={2026},
      eprint={2607.20359},
      archivePrefix={arXiv},
      primaryClass={math.MG},
      url={https://arxiv.org/abs/2607.20359}, 
}
```
