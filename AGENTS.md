# QMRITools: agent entry point

QMRITools is a Wolfram Language paclet for quantitative (muscle) MRI, written and maintained by Martijn Froeling. The
source is `QMRITools/Kernel/*.wl` (~30 subpackages, one context each, `QMRITools`<Name>``).

## Core rules

1. **Discuss before building.** List the design choices with a recommendation and wait for the answer. "I think we need
   X" opens a discussion; it is not a go.
2. **Simple is better:** less code, less logic, fewer assumptions. Look for an existing function first. Restructure the
   dispatch instead of copying a body.
3. **Do only what was asked.** Report other problems in one line; do not test or fix them.
4. **Comments:** one short line at each step inside the body, saying what, never why. None above definitions.
5. **Names:** descriptive, no single letters, also for iterators.
6. **Scoping:** `Block` by default, with bare names in the variable list. `With` only when a value must outlive the scope.
7. **Layout:** one statement per line; break long expressions at the main conditions.
8. **These rules win over plugins and skills.** No specs, plans or test scripts in the repo.
9. **The user commits.** Commit or push only when asked. The main branch is `master`.

Before the first edit of a Kernel file, and again after the conversation was summarized: read
[CodeStyle.md](agents/CodeStyle.md) and the guide of that file. Run the CodeStyle checklist (§1) on the diff before
reporting.

## Guides

| Guide | Read before |
| --- | --- |
| [CodeStyle.md](agents/CodeStyle.md) | **any** Kernel edit: checklist, style, scoping, errors, performance, intentional designs, testing |
| [DataConventions.md](agents/DataConventions.md) | passing data between functions, fits, NIfTI or gradient I/O, anything with units |
| [ToolboxStructure.md](agents/ToolboxStructure.md) | changing the loader, `PacletInfo.wl`, assets or docs; adding a package or public function; "works only on second load" |
| [MuscleBidsTools.md](agents/MuscleBidsTools.md) | changing `MuscleBidsTools.wl`, or reading or editing a study `config.json` |
| [MuscleBidsCodeMap.md](agents/MuscleBidsCodeMap.md) | a BIDS change that spans steps or the check tools: what to change together, call graphs |
| [BidsCompliance.md](agents/BidsCompliance.md) | changing BIDS file names, folders or json fields, or writing about BIDS and ORMIR-MIDS |
| [SegmentationTools.md](agents/SegmentationTools.md) | changing `SegmentationTools.wl`, segmentation inference or network training |
| [DixonTools.md](agents/DixonTools.md) | changing `DixonTools.wl`, or investigating water-fat swaps or fat fraction bias |
| [HarmonicDenoise.md](agents/HarmonicDenoise.md) | changing `HarmonicDenoiseTensor` in `DenoiseTools.wl`, or judging denoised fibre directions |
| [EPGT2.md](agents/EPGT2.md) | changing the EPG code in `RelaxometryTools.wl` or `GetPulseProfile`, or investigating T2 water or EPG fat fraction |
| [JcouplingTools.md](agents/JcouplingTools.md) | changing `JcouplingTools.wl`, spin systems or spectral basis functions, or simulating J-coupled fat |
| [FasciculationTools.md](agents/FasciculationTools.md) | changing `FasciculationTools.wl`, or investigating missed or false fasciculations |

The Muscle-BIDS user manual is `QMRITools/BIDS Example/BIDS-config.md`, with example configs next to it.

## Working in this repo

- **Load the dev version**: `<< QMRIToolsDev`` in a notebook (a small local helper paclet, not in this repo). In a
  script: `PacletDirectoryLoad["<repo>/QMRITools"]; Get["QMRITools`"]`, where `<repo>` is the local clone.
- **Test what you assume.** Private symbols need their full context, e.g.
  `` QMRITools`SegmentationTools`Private`NormDat ``.
  - `wolframscript -file test.wls`, with the script outside the repo: a fresh kernel, the safe way to confirm a change.
  - The Wolfram MCP server, if connected: quick checks (`WolframLanguageEvaluator`), static issues (`CodeInspector`),
    notebooks (`ReadNotebook`). After editing package files use a fresh kernel, not a partial reload.
- **Callers**: before changing a function run `wolframscript -file agents/callgraph.wls callers NormDat 2` (a few
  seconds; `callees` works too). For work across packages read `agents/callgraph/overview.md` (gitignored; made by
  `wolframscript -file agents/callgraph.wls`, ~20 s, needs the CodeGraph paclet installed or cloned next to this repo).
  Regenerate it only when it is missing, when a finished feature moved definitions, or when asked. It misses calls built
  at runtime (`ToExpression`, `Symbol[...]`, `LinkWrite`) and notebooks outside the repo.
- **Unused is not dead.** Research notebooks outside the repo call the package. Ask before calling a function unused.
- **Public symbols** need a `::usage` in the front "Usage Notes" section, and `Options`/`SyntaxInformation`. Otherwise the
  function stays private.
- **Documentation notebooks and guide pages** are rebuilt by the user in one batch before a release. Do not edit them or
  run `agents/guidecheck.wls` per change; mention that they are stale.
- **The repo is public.** No local paths, study names or subject numbers in it.

## Keeping the guides current

When you change behaviour, naming, config keys or the status of a quirk, update the matching guide in the same change.
A new guide goes in `agents/` and gets a row in the table above. Every guide has the same order, without the parts it
does not need:

1. **Rules**: what not to break, with a pointer to the section that explains it.
2. **How it works**: pipeline, model, conventions, details.
3. **Recipes** and **function index**.
4. **Quirks**: open and intentional ones. Ask the user before fixing an open one.
5. **Log**: fixed quirks (one line each, so they are not fixed again) and validation.

State current behaviour and the reason behind intentional designs. Leave out line numbers, dates, timings and "before X
it did Y"; history belongs in `CHANGELOG.md` and commit messages. Q numbers never change.
