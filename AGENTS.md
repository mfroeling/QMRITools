# QMRITools: agent entry point

QMRITools is a Wolfram Language paclet for quantitative (muscle) MRI. It is written and maintained by Martijn
Froeling. The source is `QMRITools/Kernel/*.wl` (~30 subpackages, one context each, `QMRITools`<Name>``).

This file is the index for all agent documentation. The guides live in the `agents/` folder next to this file. Read the guide for the file you are about to change **before** editing it.

## Documentation

| Guide | Read when | Covers |
| --- | --- | --- |
| [CodeStyle.md](agents/CodeStyle.md) | **always**, before any edit | house style (comments, `Block`/`With`, overloads, no duplication), file anatomy, logging, error handling, intentional designs that look like bugs, how to work with the user, pre-edit checklist |
| [DataConventions.md](agents/DataConventions.md) | passing data between functions, writing a fit, NIfTI or gradient I/O, anything with units | array layouts (`{z, t, y, x}`, tensor `{6, z, y, x}`), `vox = {z, y, x}`, NIfTI import/export defaults, diffusion/IVIM/relaxometry/Dixon units (including the Dixon seconds-vs-ms discrepancy), masks and labels, normalisation, sanity-check ranges |
| [ToolboxStructure.md](agents/ToolboxStructure.md) | changing the loader (`Kernel/QMRITools.wl`), `PacletInfo.wl`, the package list, assets or docs; adding a package or public function; "works only on second load" problems | paclet layout, assets per OS, the loader step by step, the depth-first cascade and required second `Get` pass (shadow symbols), dev reload caveats, package map with measured dependencies and cycles, documentation and build, doc gaps, checklists |
| [MuscleBidsTools.md](agents/MuscleBidsTools.md) | changing `MuscleBidsTools.wl`, or reading or editing a study `config.json` | the 7-step Muscle-BIDS pipeline: call chain, folder layout, file naming, every config key the code reads, check files, history of the old `BIDS-config.docx`, quirk list, recipes, the user manual `QMRITools/BIDS Example/BIDS-config.md` and how to rebuild its PDF |
| [MuscleBidsCodeMap.md](agents/MuscleBidsCodeMap.md) | getting the big picture of `MuscleBidsTools.wl` before a change that spans steps or the check tools | Mermaid call graphs: the five layers, the driver, the shared name/config/json helpers, each worker and the toolbox functions it calls, the check/report/GUI side, and a table of couplings (change one, check the other) |
| [BidsCompliance.md](agents/BidsCompliance.md) | changing file names, folders or sidecar json fields of Muscle-BIDS, or writing about its relation to BIDS and ORMIR-MIDS | where Muscle-BIDS agrees with and deviates from BIDS and ORMIR-MIDS (naming, folders, echo layout, units, json fields, dataset files, derivatives), possible fixes ranked by effort and risk, migration notes |
| [SegmentationTools.md](agents/SegmentationTools.md) | changing `SegmentationTools.wl`, or working on segmentation inference or network training | anatomy tables, the `SegmentData` pipeline, patching, `TrainSegmentationNetwork` and producer kernels, augmentation and masked pretraining, data prep, metrics, quirk list, recipes |
| [EPGT2.md](agents/EPGT2.md) | changing the EPG code in `RelaxometryTools.wl` (`EPGSignal`, `EPGT2Fit`, `CalibrateEPGT2Fit`, dictionaries) or `GetPulseProfile`, EPG T2 in the BIDS pipeline, or investigating T2water or EPG fat fraction bias | the BIDS `EPGT2` chain, EPG conventions (CPMG, profiles, B1 symmetry), the 90/10 adipose model and lipid fraction, fat chemical shift in the slice direction, dictionary caching, calibration methods (Keene A/B/C), quirk list, phantom validation and recipes |
| [FasciculationTools.md](agents/FasciculationTools.md) | changing `FasciculationTools.wl`, fasciculation detection in the BIDS pipeline, or investigating missed or false fasciculations | the detection pipeline, the published algorithm in `FindActC` and the 4.6.0-5.3 regression, the event table and curation (`ListActivations`, `RemoveActivations`), quirk list, simulation and diagnosis recipes |
| [DixonTools.md](agents/DixonTools.md) | changing `DixonTools.wl`, Dixon processing in the BIDS pipeline, or investigating water-fat swaps or fat fraction bias | the BIDS Dixon chain, signal model and units, `DixonPhase` (unwrap, alias selection), the IDEAL fit and its degeneracies, why swaps happen, quirk list (fixed and open, incl. precession and left-right gradient), real-data validation, phantom and light-test recipes |

### Cross-references between the guides

Each guide's header links to the related guides. The shared topics are:

- **Structure → every guide.** ToolboxStructure.md explains how a single subpackage (CodeStyle.md §2) fits into the
  loader and the dependency graph. Where a helper lives (for example `JoinSets` in ProcessingTools) is listed there.
- **Style → every guide.** Both code maps assume CodeStyle.md. Its §11 ("intentional designs") lists behaviour in both
  files that must not be "fixed".
- **BIDS ↔ Segmentation.** `MuscleBidsSegment` calls `SegmentData` (MuscleBidsTools.md §6.5 ↔ SegmentationTools.md
  §2–3). A BIDS config's `Segment.Location` is a `what` group from `$SegmentationGroups`. `MuscleBidsAnalysis` uses the
  label files and `MuscleLabelToName` (SegmentationTools.md §9).
- **Quirk lists.** Each code map ends with a numbered quirk table (MuscleBidsTools.md §9: Q1–Q16,
  SegmentationTools.md §10: Q1–Q13, DixonTools.md §7: Q1–Q29, EPGT2.md §7: Q1–Q17, FasciculationTools.md §5: Q1–Q10). Each entry is marked fixed, intentional, or open. **Ask the user before fixing an
  open one.**

## Essentials

- **Load the dev version**: `<< QMRIToolsDev`` in a notebook (a small local helper paclet, not in this repo). In a
  script: `PacletDirectoryLoad["<repo>/QMRITools"]; Get["QMRITools`"]`, where `<repo>` is the local clone.
- **Verify semantics empirically.** Private symbols need their full context, e.g.
  `` QMRITools`SegmentationTools`Private`NormDat ``. Two ways, pick what fits the check:
  - The Wolfram MCP server, if connected: a persistent kernel (`WolframLanguageEvaluator`) for quick iterative checks
    and inspecting intermediate values, `CodeInspector` for static issues in edited files, `SymbolDefinition` for
    loaded definitions, and `ReadNotebook` for research notebooks (e.g. to check whether they call a private function).
    After editing package files, don't trust a partial reload of an already loaded QMRITools (see the two-pass loader
    in ToolboxStructure.md); reload in a fresh kernel.
  - `wolframscript -file test.wls`, with test scripts outside the repo: always a fresh kernel and a clean load, so it is
    the safe way to confirm a change before reporting it.
- **Call graph**: `wolframscript -file agents/callgraph.wls` (~20 s, static, nothing evaluated) uses the CodeGraph
  paclet (installed, or cloned next to this repo as `../CodeGraph`) and writes `agents/callgraph/overview.md`,
  `defs.tsv` and `edges.tsv` (gitignored).
  - Read `overview.md` when work spans packages: layers, cycles, most used functions.
  - Before changing a function, check its callers:
    `wolframscript -file agents/callgraph.wls callers NormDat 2` (a few seconds; `callees` works too).
  - Regenerate sparingly: only when the files are missing, when finalizing a feature that adds, removes or moves
    definitions, or when the user asks. Small edits don't need a rerun; grep the source for anything added since.
  - Misses runtime-built calls (`ToExpression`, `Symbol[...]`, `LinkWrite`) and callers in notebooks outside the repo.
  For humans: ``Needs["CodeGraph`"]; cg = ImportCodeGraph["<repo>/agents/callgraph"]``, then `PackageGraph[cg]` or
  `SymbolGraph[cg, "name", depth, "In"|"Out"|"Both"]` in a notebook.
- **Guide pages** (`QMRITools/Documentation/English/Guides/*.nb`) list the functions of one toolbox each, never
  options. `wolframscript -file agents/guidecheck.wls [Toolbox ..]` (fresh kernel, ~1 min) reports per guide the
  public functions that are missing, the links that are stale or renamed, duplicates, and functions without a
  reference page. Run it after adding, renaming or removing a public function, and fix the guide to match.
- **Public symbols** need a `::usage` in the front "Usage Notes" section, and `Options`/`SyntaxInformation`.
  Otherwise the function stays private.
- **Research notebooks** that call the package live outside the repo on the author's machine. A function with no
  callers in the repo may still be used there. Ask the user before calling anything unused. Example BIDS configs
  are in `QMRITools/BIDS Example/`.
- Commit or push only when asked. The main branch is `master`.

## Keeping the guides current

When you change behaviour, naming, config keys, or a quirk's status in a documented file, update the matching guide
in the same change (section, quirk table, function index). New guides go in `agents/` and get a row in the table above.

The guides are for agents: state current behaviour, gotchas, couplings and the reason behind intentional designs.
Don't add line numbers (they go stale; grep for `^Name\[`), fix dates, "before X it did Y" history, timings or
validation runs beyond one line. A fixed quirk keeps a one-line entry so it is not "fixed" again. History belongs in
CHANGELOG.md and commit messages.
