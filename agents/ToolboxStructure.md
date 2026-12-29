# QMRITools toolbox structure and loader: agent guide

This guide shows how the paclet is organised, how it loads, how the ~28 subpackages depend on each other, and how the
documentation and build work. Read it before touching `Kernel/QMRITools.wl`, `PacletInfo.wl`, the package list, or
the docs, and whenever something "works on the second load only".

- Index of all agent docs: [AGENTS.md](../AGENTS.md). Style: [CodeStyle.md](CodeStyle.md) (§2 has the file
  anatomy of a single subpackage). Code maps: [MuscleBidsTools.md](MuscleBidsTools.md),
  [SegmentationTools.md](SegmentationTools.md).
- Counts below were measured with wolframscript at version 4.11.0 and only show the scale. Current
  per-package numbers, layers and cycles: `agents/callgraph/overview.md` (`wolframscript -file agents/callgraph.wls`).

---

## 1. Rules

- The second `Get` pass is required. Never turn the load loop into `Needs` and do not reorder `$SubPackages` as if it were
  a dependency order: the packages have cycles (§4, §6).
- Keep top-level package code free of symbols from other packages (§4).
- `...Private`PublicName` shadow symbols are normal leftovers, not a bug (§4).
- Restart the kernel after changing private helpers; a reload does not clear them (§4).
- A new user-settable `$` variable goes in the Unprotect list of `QMRITools.wl` (§3).
- Documentation notebooks and guide pages are rebuilt by the user in one batch before a release. Do not edit them or run
  `guidecheck.wls` per change; only mention that they are stale (§7).
- Network weights and external binaries are not in git (§2).

## 2. Repository and paclet layout

```text
QMRITools/                         repo root
  QMRITools/                       the paclet (PacletDirectoryLoad points here)
    PacletInfo.wl                  name, version, WolframVersion "15.0+", extensions + assets
    Kernel/                        QMRITools.wl (loader) + 29 subpackage .wl files
    Documentation/English/         Guides/ (28 .nb), ReferencePages/Symbols/ (1030 .nb), no Tutorials
    Resources/                     demo notebooks, All-Functions.nb/.pdf, DemoData.zip, SCMv8txt.zip (colour maps), GradientGUI
    NeuralNetworks/                segmentation/classifier nets + label .txt files   (*.wlnet git-ignored)
    Applications/<SystemID>/       elastix, transformix, dcm2niix, pigz binaries      (git-ignored)
    BIDS Example/                  example configs + notebook + user manual (BIDS-config.md/.pdf) for the Muscle-BIDS pipeline
  AGENTS.md, CLAUDE.md             agent entry point
  agents/                          agent guides (this folder), callgraph.wls, guidecheck.wls, build_pdf.py
  docs/                            qmritools.com Jekyll site (index.md + images), not the paclet docs
  scripts/                         Install_QMRITools.wls, Segment_Nii.wls, MuscleBids.wls (CLI), segmentGUI.nb
  buildscripts.nb                  build/release notebook (§7)
  build/, build_tools/             build output and release notes (git-ignored)
  BIDS-config.docx                 old Muscle-BIDS manual (v1.1), replaced by `BIDS Example/BIDS-config.md` (+ .pdf)
```

A fresh git clone does **not** contain the network weights or the external binaries (both git-ignored). They come
with the released `.paclet`, or have to be copied in.

### PacletInfo.wl assets (resolved by `GetAssetLocation[name]`, GeneralTools)

| Group | Asset names → files |
| --- | --- |
| Resources | `Logo`, `Functions` (All-Functions.nb), `Demo`, `Demo_Unet`, `DemoData`, `ColorData` (SCMv8txt.zip), `GradientTool` |
| NeuralNetworks | `Body` (position/side classifier), `Seg{Shoulder,Hip,Thigh,Leg}Muscle{2D,3D}`, `SegArmMuscle3D`; train label files `*TrainLabels` (N1–N7); output label files `MuscleLabels`, `MuscleLegLabels`, `MuscleShoulderLabels`, `MuscleArmLabels`, `MusclesAllLabels`, `MusclesLegAllLabels` (see SegmentationTools.md §3) |
| Windows-x86-64 | `Elastix`, `Transformix`, `ElastixLib`, `pigz`, `DcmToNii` (current dcm2niix), `DcmToNii-Own`, `DcmToNii-25/24/23/21/20/19/17` (older dcm2niix versions, picked with `DcmToNii[UseVersion->]` / BIDS `conversion.Version`) |
| MacOSX-x86-64 and MacOSX-ARM64 | `Elastix`, `Transformix`, `ElastixLib` (×2), `DcmToNii`. Both point at the same universal binaries in `Applications/MacOSX-x86-64` |
| Linux | **none declared.** Registration and DICOM conversion have no bundled binaries on Linux |

## 3. The loader, `Kernel/QMRITools.wl`, step by step

`Get["QMRITools`"]` (or `<< QMRIToolsDev``, see §5) runs this file:

1. **`$HistoryLength = 0`** for the whole session (saves memory with large arrays). This is a user-visible side
   effect: `Out[n]` and `%` history stop working after loading. Then the default `JVMArguments` of `InstallJava` are
   set to `-Xmx1024m`, needed to export large xls files. This does not start Java, and has no effect when Java already runs.
2. `BeginPackage["QMRITools`"]`. If `$VersionNumber < 13.3`, a warning dialog appears. Note that PacletInfo requires
   15.0+.
3. Flags (set them **before** `Get` to take effect):
   - `$Verbose`: echo every loading step and the full function list
   - `$Legacy`: also load `Legacy.wl`, 69 public symbols
   - `$Loaded`, `$LoadedColor`: internal state that marks a reload
4. `$SubPackages` is the ordered package list. The grouping comments in it ("core", "specific data types", "lots of
   dependencies") are **not** a real dependency order (§4). `$Contexts` = `"QMRITools`" <> #`.
   `$InstalledVersion` is read from the PacletInfo of the paclet the loader file sits in (`$InputFileName`), so a
   dev load reports the dev version, not the newest installed one; `PacletFind` is only the fallback.
5. **Reload branch** (only if `$Loaded` is True, i.e. a second `Get` in the same kernel):
   - `Quiet[Get /@ $Contexts]` to get all names;
   - for each context: `Unprotect` + `ClearAll` all public symbols, and `Remove` any `Global`` symbol with the same
     name (created when a function name was typed before loading).
6. **Load loop**: `Get[#] & /@ $Contexts`. After `ScientificColorData`, the colour maps are unzipped from the
   `ColorData` asset and registered once per kernel (`$LoadedColor`).
7. `$Loaded = True`. `$ContextsFunctions = {context, names}`. **Every public symbol gets `Protected` +
   `ReadProtected`.**
8. Then some globals are unprotected again so users can set them: `$lastElastixTemp`, `$Debug`,
   `$AmaresB1Regularization`, `$AmaresT1Values`, `$Log`, `$LogFile`. **A new
   user-settable `$` variable must be added to this list**, or assigning it fails with `Protected` errors.

Every subpackage starts with

```wolfram
BeginPackage["QMRITools`X`", Join[{"Developer`"}, Complement[QMRITools`$Contexts, {"QMRITools`X`"}]]];
```

so **every package sees every other package's public symbols**. Public symbols are exactly those that get a
`::usage` in the front section. That rule held: 0 public symbols lack a usage string.

Measured: a fresh load takes about 2 s; 953 public symbols (1022 with Legacy); 29 `QMRITools` contexts on
`$ContextPath`; no public short name is defined in two packages.

## 4. How loading really works: the depth-first cascade and the two passes

This is non-obvious and load-bearing.

- `BeginPackage[ctx, needs]` calls `Needs` on every listed context **immediately**. So the first `Get` in the loop
  (GeneralTools) starts a **depth-first cascade**. GeneralTools begins and needs ScientificColorData, which begins and
  needs LoggingTools, and so on down `$SubPackages`. The **body** of the last package (AmaresTools) is read first,
  then the bodies unwind back up to GeneralTools. Measured `$Packages` order confirms this.
- When a deep package's body is read, the packages above it in the chain have **not yet run their usage section**, so
  their public symbols don't exist yet. A reference such as `AddToLog` inside MuscleBidsTools is then created as a
  **shadow symbol** `QMRITools`MuscleBidsTools`Private`AddToLog`.
  - Measured: **223 shadow symbols** in 17 private contexts (MuscleBidsTools 79, SegmentationTools 44, SpectroTools 19,
    ShapeTools 18, …).
- The load loop then **`Get`s every package a second time**. Now all public symbols exist, every definition is
  re-read with the correct symbols, and the pass-1 definitions are overwritten (same left-hand sides).
  - Measured: **0 live definitions reference a shadow symbol.** The shadows are inert, empty leftovers.

Consequences and rules:

- **The second pass is required, not redundant.** The loader comment "on a first load … there is no need to load
  everything twice" refers only to the reload branch. In practice every package except GeneralTools is read twice on
  every fresh load. Never "optimise" the loop to `Needs`, and don't reorder it assuming it is a dependency order.
- **Top-level code in a package (outside definitions) runs in both passes.** In pass 1, cross-package symbols are
  still unresolved. Keep top-level code to System symbols and the package's own symbols (for example
  `compress = ($OperatingSystem === "Windows")`). Put anything that needs another package inside a function, or in
  the loader after the loop (like the colour-data step).
- Seeing a symbol like `QMRITools`X`Private`SomePublicName` while debugging is normal. It is only a problem if a live
  definition uses it. The check script in §9 finds those.
- **Dev reload caveat.** The reload branch clears only **public** symbols. Private definitions survive a second `Get`:
  - A renamed or re-patterned private helper keeps its old `DownValues` next to the new ones.
  - Memoised private caches persist (for example `GetNeuralNetI`, the segmentation network cache).
  - When private helpers are removed or their argument patterns change, **restart the kernel** (or `ClearAll` that
    private context) instead of relying on the reload.

## 5. Development loading

- `QMRIToolsDev` is a tiny local paclet (kept outside this repo) whose kernel file does
  `PacletDirectoryLoad["<repo>/QMRITools"]; PacletDataRebuild[]; Get["QMRITools`"]`, with `<repo>` the local clone.
  `<< QMRIToolsDev`` therefore loads the working tree instead of the installed paclet.
- In scripts, use the same two lines without the rebuild. Test scripts go outside the repo.
- Code that starts sub-kernels must load the same version there. `LaunchTrainingKernels` (SegmentationTools) checks
  whether the paclet location contains `"workspace"` and loads `QMRIToolsDev`` or `QMRITools`` accordingly.
- Because of the `Protected` attribute, redefining a public function in a notebook fails unless you `Unprotect` it
  first. Reloading via `<< QMRIToolsDev`` is the normal way to pick up edits.

## 6. Package map and measured dependencies

Columns: the guide page's description, which packages it **uses** (references their public symbols), and **used by**
(how many packages reference it).

| Package | Description (main guide) | Uses | Used by |
| --- | --- | --- | --- |
| GeneralTools | shared helpers (assets, crop, cut, rescale, monitor, conversions, `CholeskySolve` for compiled fits) | none | **25** |
| ScientificColorData | registers Crameri scientific colour maps at load | none | 0 (via `ColorData` names) |
| LoggingTools | `$Log`, `AddToLog`, check files | General | 1 |
| MaskingTools | masks and segmentations | Elastix, General | **18** |
| NiftiTools | nii import/export, `DcmToNii` | General, Masking, Plotting, Processing | 4 |
| ElastixTools | registration via elastix | General, Masking, Nifti, Tensor | 6 |
| PlottingTools | visualisation | General, Masking, Tensor | **10** |
| MuscleBidsTools | Muscle-BIDS pipeline | 17 packages | 0 (top-level application) |
| NeuralNetworkTools | UNet building, losses, class encoding | General, Masking, Plotting | 1 |
| DixonTools | Dixon reconstruction | General, Gradient, Masking, Processing, Relaxometry | 2 |
| IVIMTools | IVIM fitting | General, Gradient | 1 |
| DenoiseTools | PCA / other denoising | Elastix, General, Masking, Processing, Tensor, Tractography | 2 |
| CardiacTools | cardiac MRI | General, Masking, Plotting, Processing | 1 |
| RelaxometryTools | T2 / T1 / T1rho, EPG | General, Masking, Processing | 3 |
| GradientTools | diffusion gradients, b-matrices, nonlinearity | Elastix, General, Plotting, Tensor | 6 |
| TensorTools | DTI fitting and parameters | General, Gradient, Masking, Processing | 8 |
| JcouplingTools | J-coupled spectra simulation | General | 2 |
| SpectroTools | MRS fitting and processing | Cardiac, General, Jcoupling, Plotting, Reconstruction | 2 |
| ReconstructionTools | basic recon, coil combination | Denoise, General | 3 |
| TractographyTools | fibre tractography | General, Masking, Plotting, Tensor | 3 |
| ProcessingTools | general processing (`JoinSets`, `SplitSets`, …) | Elastix, General, Masking, Reconstruction, Tensor, Tractography | **10** |
| FasciculationTools | fasciculation detection | General, Gradient, Masking, Plotting | 1 |
| SimulationTools | DWI/DTI/Dixon/EPG simulation | General, Gradient, Masking, Processing, Relaxometry, Spectro, Tensor | 1 |
| CoilTools | coil/SNR analysis | General, Masking, Nifti, Plotting, Processing | 0 |
| TaggingTools | tagging MRI | General, Masking | 0 |
| SegmentationTools | CNN segmentation | General, Masking, NeuralNetwork, Nifti, Processing | 1 (MuscleBids) |
| ShapeTools | shape models | Elastix, General, Masking, Plotting | 0 |
| AmaresTools | AMARES MRS fitting | Dixon, Jcoupling, Reconstruction, Spectro | 0 |
| Legacy (optional) | old functions, incl. a commented-out old `MakeUnet` | – | – |

Reading the graph:

- **Foundation** (widely used): GeneralTools → MaskingTools → Plotting / Processing / Tensor / Elastix / Gradient.
- **Leaf applications** (nothing depends on them): MuscleBidsTools, CoilTools, TaggingTools, ShapeTools, AmaresTools.
  MuscleBidsTools sits on top of almost everything.
- **There are dependency cycles** (from the "Uses" column):
  - direct: MaskingTools ↔ ElastixTools, TensorTools ↔ ProcessingTools, GradientTools ↔ TensorTools;
  - longer: NiftiTools → ProcessingTools → ElastixTools → NiftiTools, and
    TractographyTools → TensorTools → ProcessingTools → TractographyTools;
  - SegmentationTools ↔ NeuralNetworkTools, via the public `FindPatchDim` call in
    `AnalyzeNetworkFeatures`.

  `agents/callgraph.wls` recomputes these as strongly connected groups.

  This is why the all-see-all
  `BeginPackage` plus two passes (§4) is needed. **No package order could load in a single pass.** Don't try to
  "fix" the order.
- Where a helper lives is not always where you'd guess. For example `JoinSets` and `SplitSets` are in
  ProcessingTools, `DcmToNii` is in NiftiTools, `GetAssetLocation`, `ConvertExtension` and `MonitorFunction` are in
  GeneralTools, `CheckFile` and `MakeCheckFile` are in LoggingTools. Grep for `^Name\[` in `Kernel/` before assuming.

## 7. Documentation and build

**Paclet documentation** (`QMRITools/Documentation/English`):

- **Main guide** `Guides/QMRITools.nb`: an abstract, then one `GuideText` cell per package (a link plus a one-line
  description, the source of the descriptions in §6).
- **Package guides** `Guides/<Package>.nb` (28, hand-maintained): a title, an abstract, and flat
  `InlineGuideFunctionListing` groups of function links. Only GeneralTools uses `GuideFunctionsSubsection`
  subsections. **Options are not listed on guides**, only functions.
- **Reference pages** `ReferencePages/Symbols/<Symbol>.nb` (1030): one per public symbol and option, generated from
  the usage strings. The notebooks carry `DocuToolsSettings` metadata, then get edited and built.
- There are no tutorials. The `docs/` folder at the repo root is the website, not paclet docs.

**Build** (`buildscripts.nb`, run by hand in the front end; uses `PacletTools`` and `DocumentationBuild``):

- `ApplicationBuild[location, opts]`:
  - copies the `.wl` files (plus the extension files with `RebuildExtentions`) and `PacletInfo.wl` to
    `build/QMRITools`;
  - `RebuildDoc` → `PacletDocumentationBuild`;
  - `MakePaclet` → `CreatePacletArchive`;
  - `MakePacletSite`;
  - `PushRelese` → GitHub release through the `gh` CLI, with `ReleaseTitle` and `ReleaseNote`;
  - `InstallApplication`.
- Helpers: `BuildHTMLDoc` (writes `build/QMRITools-html`), `CheckDocumentation`, `FuncTable`, `ShowStatus`.
- Release notes live in `build/note_<version>.md`.

**Guide pages** must list every public function of their toolbox, never options: `wolframscript -file
agents/guidecheck.wls` reports the gaps. The docs (`.nb`) are rebuilt by the user in one batch before a release; don't
edit them per change.

## 8. Checklists

**Add a public function to an existing package:**

1. Add the `::usage` string in the front "Usage Notes" section, and a `::tag` message in "Error Messages" if needed.
2. Add `Options[f]` and `SyntaxInformation[f]`, then the definition in its own `(* ::Subsubsection::Closed:: *)` cell.
3. Keep top-level code free of cross-package symbols (§4).
4. The docs are the user's pre-release build step (reference page, guide link). Mention it; don't hand-edit
   notebooks unasked.
5. Reload with `<< QMRIToolsDev``. After changing private helper patterns, restart the kernel.

**Add a user-settable global** (a tuning constant; debug output needs no new global, see `$Debug` in CodeStyle.md §8): define it in the package, then **add it to the
Unprotect list at the end of `QMRITools.wl`**.

**Add a new subpackage:**

1. Create `Kernel/NewTools.wl` with the standard `BeginPackage[... Complement[QMRITools`$Contexts, ...]]` header.
2. Add it to `$SubPackages` in `QMRITools.wl`, after the packages it mostly uses.
3. Add `Guides/NewTools.nb` and a `GuideText` link on the main guide.
4. Update §6 of this guide and AGENTS.md if it gets its own agent guide.

**Add an asset:** put the file under `Resources/`, `NeuralNetworks/` or `Applications/<SystemID>/`, register it in
`PacletInfo.wl` (per SystemID for binaries), and fetch it with `GetAssetLocation["Name"]`. Remember the Linux gap.

## 9. Reproducing the measurements

All checks are short wolframscript scripts that load the dev paclet
(`PacletDirectoryLoad[...]; Get["QMRITools`"]`) and then:

- **Load order**: `Select[$Packages, StringStartsQ[#, "QMRITools"] &]`. The newest is first, so the reversed list is
  the begin order.
- **Shadow symbols**: private names whose short name equals any public short name,
  `Select[Names[ctx <> "Private`*"], MemberQ[publicShortNames, Last@StringSplit[#, "`"]] &]`.
- **Live shadow references**:
  - clear `Protected` and `ReadProtected` on all names;
  - for every name, collect `DownValues`/`UpValues`/`SubValues`/`OwnValues`/`Options` with
    `Function[s, Hold @@ {{DownValues[s], …}}, HoldAll]`, keeping `Hold @@` so the values actually evaluate;
  - check `FreeQ` against each shadow symbol.
- Dependencies and guide coverage: use `agents/callgraph.wls` and `agents/guidecheck.wls`.
