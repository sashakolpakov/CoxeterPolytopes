# Repository layout

The publication layout follows the separation used in `PseudoArithmetic`:
manuscripts, local upload packages, current release metadata, audits and
research history have distinct homes.

| Location | Contents |
|---|---|
| `arxiv/` | Four prepared manuscripts within the three paper families and their [submission selection](../arxiv/SUBMISSION.md) |
| `arxiv/hyperbolic_coxeter_dimension_bounds/` | Concise 57/17/15 manuscript, matching PDF, bibliography and exact proof-addendum map |
| `arxiv/linear_programming_dimension_bounds/` | Canonical LP companion submission: single TeX source, bibliography, BBL, matching PDF and build guide |
| `manuscripts/linear_programming_dimension_bounds/` | Working reference for the LP companion, with the proof map and links to the canonical source and archived editions |
| `manuscripts/addenda/dimension_bounds_20261030/` | Complete geometric proof supplement, including the compact support-intersection argument, its bibliography and its matching PDF |
| `dist/` | Latest local upload ZIP and checksum; generated and ignored by Git |
| `release/manifest.json` | Current manuscript and package index |
| `release/dimension_bounds/` | Concise-edition preparation and typesetting receipts |
| `release/linear_programming_dimension_bounds/` | LP submission build and local source-package receipts |
| `release/hexagon/` | [Hexagon submission history](../release/hexagon/README.md) and consolidated public receipts |
| `repro/` | Reproduction instructions, pinned requirements, input and archive manifests |
| `repro/dimension_bounds/` | Current 57/17/15 proposition-to-proof, checker, input and conditional Lean companion |
| [repro/lp_dimension_bounds/](../repro/lp_dimension_bounds/README.md) | Named disjoint-support witnesses, local exclusion identifiers and exact replay instructions for the compact LP proofs |
| `formal/` | Lean sources, project pins, certificates and retained verification inputs |
| `results/`, `data/` | Scientific results, certificates, exact inputs and execution evidence at their recorded paths |
| `audit/` | Repository organization checks, priority evidence and typesetting admission records |
| `notes/` | Guide to research notes; local exploratory scripts under ignored `notes/experiments/` |
| `notes/lp/` | Completed 57/17/15 LP [proof index, reading guide and formulations](../notes/lp/README.md), exact certificates and required manuscript inputs |
| `docs/history/` | Ignored local session history and byte-verified archives of old publication administration |
| `.publication/` | Protected prepared bulk archives, primary reference inputs, generated sites and local publication settings |

## Historical records and fixed input paths

The full proof addenda, six accepted TeX editions and exact checker inputs
remain at their established paths. This retains source hashes and the
meaning of the historical execution records. `GOAL.md` and
`RESEARCH_PLAN.md` are ignored local history but are also named by retained
checkpoint scripts; their original paths are preserved.

Old publication staging lists, commit-message drafts, workflow watches and
assembly records have been removed from the live staging area. Their exact
bytes are retained in:

```text
docs/history/publication_admin_20261104.tar.gz
docs/history/publication_admin_20261104_manifest.json
```

The manifest records every original path, length and SHA-256 hash. Every
archived member was read back and compared before its loose copy was
removed. The [cleanup receipt](../audit/repository_cleanup_20261104.json)
records the operation and protected manuscript hashes. Historical paths
inside that archive can be restored when needed; the archive is local
administration and is not part of the public proof package.

The 21–23 November finite-volume additional-constraint search was removed
at the author's request, including its experimental sources, generated
models, notes and continuation files. It was uncommitted and established
no improved bound. Commit `60303a81` is the published LP-manuscript
checkpoint; the completed 57/17/15 LP sources, certificates and retained
verification inputs remain in place.

The cancelled long expansion and superseded presentation bookkeeping are
also retained in the ignored `docs/history/cancelled_dimension_expansion_20261104.tar.gz`,
with a per-file manifest and verified byte restoration. They are not current
submission sources. The original complete proof edition remains available
in `manuscripts/addenda/dimension_bounds_20261030/`.

The retired Hexagon workflows, raw private receipts and superseded unpacked
LP submission package are in `docs/history/hexagon_submissions_20261204.tar.gz`.
The owner-only `docs/history/workspace_consolidation_20261204.json` records
original paths, relocated public records and verified per-file hashes. The API
credential is stored separately in `.publication/hexagon/api_key.local`.

The December 3 LP documentation build is at `.publication/lp_v2_docs/` in
this checkout. Its build receipt already used that relative path. The former
linked worktree pointed to a commit reachable from `main`. The site files
were the worktree's only distinct local files and were checked byte-for-byte
before it was removed.

## Generated products

Lean objects, TeX intermediates, Python caches, temporary sites and local
upload archives remain untracked. Final PDFs, scientific certificates,
verification stdout, failures and proof sources are retained. The cleanup
found no remaining Lean or TeX compiler products in this checkout.

The separate 936-file/33-archive research payload was not altered or
uploaded. The [public-data guide](../repro/PUBLIC_DATA.md) records its
availability independently of source packaging.

## December graph revision and cleanup plan

1. Keep one editable LP reference at `arxiv/linear_programming_dimension_bounds/`.
   The working manuscript index points to that source. The release manifest
   identifies the commit containing the November edition and its build inputs.
2. Use the geometric article and its supplement for the proofs of the local
   inequalities and catalogue coverage. In both texts identify the support
   intersection graph used to combine the compact inequalities.
3. Give the graph argument its own Lean entry. Read the published catalogue
   and selections, verify independent supports and their rational totals, and
   name the local theorem for every direct exclusion. The finite-volume proof
   keeps its own incidence calculation.
4. Build the geometric sources, bind each PDF and bibliography to its source,
   and update the theorem maps and current edition guides. Cite the original
   execution ledger for each earlier proof.
5. Remove loose solver outputs after checking their archived bytes and their
   uses by current models, preflight checks and restart commands. The
   [cleanup inventory](../audit/graph_revision_cleanup_20261204.json) records
   each deletion and the reasons for keeping the remaining inputs and bases.
