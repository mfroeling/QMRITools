# QMRITools code style and working agreements (for agents)

These are the house conventions for the Wolfram Language code in `QMRITools/Kernel/*.wl` (~30 files, ~45k lines),
and for how to work with the author (Martijn Froeling). **Match the surrounding code, and follow these rules even when
your own default or a plugin says otherwise.**

Index of all agent docs: [AGENTS.md](../AGENTS.md). Related: [MuscleBidsTools.md](MuscleBidsTools.md)
(BIDS pipeline map), [SegmentationTools.md](SegmentationTools.md) (segmentation map),
[ToolboxStructure.md](ToolboxStructure.md) (loader, package graph, docs/build).

---

## 1. Checklist for every edit

The core rules are in [AGENTS.md](../AGENTS.md). Check these points on the diff before reporting:

- [ ] Design choices were discussed and answered before building. No existing function already does this.
- [ ] No copied bodies: the dispatch is restructured instead (§4). Nothing added that was not asked.
- [ ] Comments: one short what-line per step inside the body, none above definitions, no reasons, nearby ones still
      accurate (§7).
- [ ] Descriptive names, also for iterators; no single letters (§6).
- [ ] Variable lists hold bare names, every local is declared, `With` only where a value must outlive the scope (§5).
- [ ] One statement per line; long expressions broken at the main conditions (§3).
- [ ] New public symbol: usage string in the front section, `Options` and `SyntaxInformation`. New message: declared in
      the front "Error Messages" block (§2).
- [ ] Debug code and `(*close ...*)` markers kept (§3, §7).
- [ ] Behaviour you rely on was tested with wolframscript when not obvious (§12).
- [ ] MuscleBids: output names unchanged, or every later step updated (MuscleBidsTools.md §5, §10).
- [ ] The guide of the changed file is updated.

---

## 2. File anatomy (every Kernel file)

```wolfram
(* ::Package:: *)

(* ::Title:: *)
(*QMRITools XxxTools*)

(* ::Subtitle:: *)
(*Written by: Martijn Froeling, PhD*)
(*m.froeling@gmail.com*)

(* ::Section:: *)
(*Begin Package*)

BeginPackage["QMRITools`XxxTools`", Join[{"Developer`"}, Complement[QMRITools`$Contexts, {"QMRITools`XxxTools`"}]]];

(* ::Section:: *)
(*Usage Notes*)

(* ::Subsection::Closed:: *)
(*Functions*)
PublicFunction::usage = "PublicFunction[x] does ...
PublicFunction[x, y] same but ...";

(* ::Subsection::Closed:: *)
(*Options*)
SomeOption::usage = "SomeOption is an option for PublicFunction. ...";

(* ::Subsection::Closed:: *)
(*Error Messages*)
PublicFunction::tag = "Message text with `1`.";

(* ::Section:: *)
(*Functions*)

Begin["`Private`"]

(* ::Subsection:: *)
(*Group name*)

(* ::Subsubsection::Closed:: *)
(*PublicFunction*)

Options[PublicFunction] = {...};

SyntaxInformation[PublicFunction] = {"ArgumentsPattern" -> {_, _., OptionsPattern[]}};

PublicFunction[...] := ...

(* ::Section:: *)
(*End Package*)

End[]

EndPackage[]
```

- **All `::usage` strings go in the front "Usage Notes" section**, never next to the implementation. Options get their
  own subsection.
- **All `f::tag` message declarations go in the front "Error Messages" subsection**, one block per function.
- Each function sits in its own `(* ::Subsubsection::Closed:: *)` cell. These cell markers are the navigation
  structure and must be preserved exactly (the files are also edited as notebooks).
- A private helper has no `::usage` and lives after `Begin["`Private`"]`.
- Every subpackage sees every other subpackage's public symbols through `QMRITools`$Contexts`.
- Leave two blank lines between cells and one blank line between overloads of the same function.
- One statement per line. Do not chain several `a; b; c` assignments or calls on one line, also inside `If` branches and
  button actions: write each on its own line, so the body reads top to bottom.

## 3. Formatting

- **Tabs** for indentation, no alignment with spaces.
- A long `Block` locals list (`Module`, `DynamicModule` alike) wraps with the locals at two tabs and `},` at one tab.
  Keep them on one line when they fit, and only group them over several lines when they run long:

  ```wolfram
  F[x_] := Block[{
  		a, b, c, d, e, f
  	},
  	body
  ]
  ```

- **Break dense expressions at the main conditions**, so the structure reads top to bottom. Short inner expressions
  stay inline.
  - `If` gets condition, then-branch and else-branch on separate lines, also for `{}` or `""` fallbacks.
  - `Which` and `Switch` get one condition/result pair per line.
  - A returned association gets one key per line.
  - A call with several arguments or options (`Cell`, `StyleBox`, `Button`, a long `Join`) gets one argument or option
    per line, or the constants on one line and the long call on the next.
  - A long right-hand side breaks after the operator (`/@`, `<>`) with the continuation indented.

  ```wolfram
  checks = If[checkSteps === {},
  	<||>,
  	KeyTake[BidsCheckFiles[dir, subs, imOut], checkSteps]
  ];
  ```

- **`Table[body, {x, list}]` instead of `Function[x, body] /@ list`** when the per-item body needs a name. The inner
  map stays a pure function: `f[x, #]& /@ g[x]`. Use `KeyValueMap` instead of `Keys` plus repeated `assoc[#]` lookups.
- **A long `Button` or `Dynamic` action becomes a named helper** defined in the `DynamicModule` body (like `row`,
  `exist`), with its own `Block` for locals, so the control stays one line:
  `Button["Delete selected", delFiles[step, list], Method -> "Queued"]`.

- Closing brackets of long `Table`/`Switch`/`If` bodies get a trailing comment:
  `, {set, sets}](*close loop over sets*)`, `];(*close method switch*)`.
- Visual separators inside long functions: `(*-------------------------------------------*)` banners around
  each `Switch` case, and `(* -------------- Logging -------------- *)` style dividers.

## 4. Definitions and dispatch

- **No duplicated logic.** Before adding a case that resembles existing ones, restructure the dispatch: a `Switch`
  becomes gated `If`s, a pattern gets broader, a helper gets extracted. Never copy a body and tweak it.
- **Compact code.** Setup or teardown shared by both `If` branches runs once, outside them. Test a condition once. Pure
  functions and `/@` instead of `Do`/`For`; `Table` when the body needs a named iterator (§3).
- Public function scaffold: `Options[f]` → `SyntaxInformation[f]` → the definitions.
- **Optional or polymorphic arguments use overloads, not internal `If[Head[x]===...]`:**
  - *Arity overloading*: the short form fills defaults and tail-calls the full form:
    `Mask[dat_?ArrayQ, opts:OptionsPattern[]] := Mask[dat, {0,0}, opts]`.
  - *Shape overloading*: dispatch on pattern tests (`_?StringQ`, `_?AssociationQ`, `_?ListQ`, `list:{_?AssociationQ ..}`).
    Lists usually map onto the scalar form: `GenerateBidsName[list:{_?AssociationQ..}] := GenerateBidsName /@ list`.
  - Pipeline entry points use a 3-tier chain: `f[dir]` → `f[dir, config]` → `f[in, out, desc]`
    (see MuscleBidsTools.md §4).
- **Overload on the shape of an argument, `Switch` on its value.** An argument that is one of a few literal strings
  (`"Protocol"`, `"Labels"`, `"Convert"` in `BidsCheckRows`) is a value, not a shape: use one definition with a `Switch`
  so the cases sit together and share their setup. Do not write one overload per literal string.
- **`Switch` on string option values** for mutually exclusive dispatch. Use `Which` for condition chains. When a new
  variant shares behaviour with several existing cases, use independent `MemberQ`-gated `If`s. The
  precedent is `Dixon-A` in `BidsProcessDixon`:

  ```wolfram
  If[MemberQ[{"Dixon-S", "Dixon-P", "Dixon-A"}, met], (*branch 1*) ...];
  If[MemberQ[{"Dixon", "Dixon-B", "Dixon-A"}, met], (*branch 2*) ...];
  ```

  Each branch has its own "files not found → skip" guard, so no branch needs to know about the others.
- Options: read them all at once, `{a, b, c} = OptionValue[{OptA, OptB, OptC}];`.
- Pass options through with `opts` / `FilterRules[{opts}, Options[g]]` where needed.

## 5. Scoping in detail

- `Block` everywhere, with dynamic scope. `Module` is legacy (mostly in `Legacy.wl` and a few older files), so do not
  introduce it.
- **Variable lists hold bare names only**, for `Block`, `Module` and `DynamicModule`:
  `Block[{t0}, t0 = AbsoluteTime[]; ...]`, not `Block[{t0 = AbsoluteTime[]}, ...]`. All logic is in the body.
- A `DynamicModule` view that needs a slow scan computes it in an enclosing `With` and assigns it in the body
  (`With[{scan = ...}, DynamicModule[{rows}, rows = scan; ...]]`): the body runs when the window is drawn, so a scan
  there ends in "Unresolved Dynamic Content" (MuscleBidsTools.md §9).
- A `Dynamic` passed into a nested `DynamicModule` view needs a unique variable name. An inner variable with the same
  name captures it, because both become `x$$` (check with `ToBoxes`).
- `With` is correct and required when:
  - a closure or pure function is **returned** or **stored** (for example in an options list), which would otherwise
    capture a `Block` local that vanishes;
  - code is sent to a remote kernel with `LinkWrite[link, Unevaluated[...]]`. Master-side values must be spliced in:
    `With[{l = load}, LinkWrite[link, Unevaluated[Get[l]]]]`. Plain function parameters (`f[link_, x_] := ...`,
    `#1`) are already substituted and **do not** need `With`.
    A public symbol in the same expression as the `Get` that loads its package arrives as an empty `Global``
    symbol: send its full name as a string and `ToExpression` it after the load;
  - `ParallelSubmit`/`DistributeDefinitions` closures bake in runtime-local values.
- When a nested `With` exists only to share one computed value, promote that value to a **function parameter**
  instead (`OneCycleSchedule[br_, rounds_, itt_]`).
- Prefer `f[#] & /@ Range[n]` over `Table[With[{qi = i}, f[qi]], {i, n}]` when `f` is not HoldAll.
- A package that calls a private helper of another package uses its full context, and the call gets a row in the
  couplings table of MuscleBidsCodeMap.md (or the guide of the calling package). Make the helper public instead when
  users need it.
- Private symbols are not on `$ContextPath` outside the package. In test scripts use the full context,
  `` QMRITools`SegmentationTools`Private`SetMXenvironment `` or `ToExpression["QMRITools`MuscleBidsTools`Private`" <> "SubNameToBids"]`.

## 6. Naming

- Public functions are PascalCase and verb-first: `MaskData`, `TensorCalc`, `MuscleBidsMerge`.
- Internal worker of a public function: suffix `I` (`MuscleBidsProcessI`, `BidsDcmToNiiI`).
- Compiled variants: suffix `C` (`DotC`, `SaltAndRiceC`). Vectorised or interpreted siblings: `V` or `I`.
- Locals are short lowercase abbreviations, reused consistently: `dat`/`data`, `vox`, `dim`, `mask`, `seg`, `grad`,
  `val` (bvals), `mon`, `fol`, `out`, `met`, `opts`, `pos`.
- Package flags get a `$` prefix: `$AmaresT1Values`. Message tags are short fragments: `Mask::tresh`,
  `CheckDataDescription::man`.
- MuscleBids outputs: **the local variable name equals the output file suffix**. Files are exported with
  `ToExpression[Context[con] <> name]`, so renaming a variable renames a file.
- No single-letter names for iterators or helper locals: use descriptive names (`outName`, `setNr`, `fLow`, `pos1`).
  A loop that looks up symbols by name (`ToExpression[con <> name]`) shares the Private context with its iterator, so
  a short iterator can collide with a local or an output name without any error.

## 7. Comments

One short line at each step inside a function body, saying *what* the code does, never *why*. Code without any comments
is not wanted either; only one-line definitions go without. No comments above a definition (a
description goes as the first line in the body), no multi-line comments.

Good (existing style):

```wolfram
(*get random dataset*)
(*check if files are already done*)
(*returns {links, nProducers} - links is {} for the "Parallel" path*)
```

Bad (these were rejected):

```wolfram
(* This helper launches the training kernels. It returns a pair where the first
   element is the list of links and the second is the number of producers. *)
F[x_] := ...

(*use 0.2 because 0.1 made the validation set too small for the smaller cohorts*)
```

- Keep comments **accurate**. After changing a value or reordering lines, re-check nearby comments. A stale
  "10%" after a change to `0.2` was caught, and so was a comment left above the wrong line.
- **Keep commented-out debug scaffolding** (`(*If[...,Print[...]];*)`, `(*echo = Lookup[...];*)`). The user reuses it.
  Do not clean it up unless asked.
- `(*TODO ...*)` blocks the user wrote stay as they are.

## 8. Logging and debugging idioms

- BIDS code: `(*-----*)AddToLog[{"msg", value}, level, True]`. The `(*-----*)` prefix marks log lines visually.
  `level` is indentation (0–5). `True` adds a timestamp (it can go before or after the level).
- `debugBids[...]` prints only when `"Bids"` is in `QMRITools`$Debug` (a tag, a list of tags, or `All`). Sprinkle
  these generously in pipeline code (paths, dimensions). They are cheap and the user relies on them.
- Every toolbox keeps a one-line local wrapper over the shared `DebugPrint` (GeneralTools), e.g.
  `debugBids[x___] := DebugPrint["Bids", x];`. A new toolbox adds a wrapper with a new tag, no new global and no
  Unprotect entry. Parallel kernels do not share `$Debug`.
- `DebugPrint` shows its arguments through `MonitorFunction` (`Echo` in a notebook, `>> ` text elsewhere), labeled
  `[Tag]`, so debug and monitor output look the same. Multiple arguments are joined into one line. The `Monitor`
  options of the public functions are separate and do not switch debug output.
- Other files: a `MonitorCalc`/`Monitor` option controls `PrintTemporary`/progress output. Pass `MonitorCalc->False`
  when calling from a pipeline.

## 9. Error handling

- Targeted, not exhaustive. Guard the 2–3 failure modes that are known to happen near the top of a function:
  `Return[Message[f::tag, x]; $Failed]`. Nested guards use `Return[..., Block]`, the deliberate two-argument form.
- Much validation is implicit: a pattern test fails to match and the call stays unevaluated. **Do not add broad
  defensive checks.**
- Pipeline code logs and skips (`AddToLog[...]; Return[]`) instead of throwing, so one bad subject does not stop a
  batch. When the data itself is refused it also writes `Check -> "error"`, so the report shows it as an error and the
  next run tries again. Missing inputs (an earlier step did not run) only log.
- Prefer a usable empty result over a `$Failed` that every caller must catch, e.g. `FindCrop` gives the full range for an
  empty mask.
- `Quiet@` is used around known-noisy calls (`Quiet[CreateDirectory[...]]`, `Quiet@GetConfig`). Do not spread it
  further.

## 10. Performance idioms

- Numeric inner loops use typed `Compile[..., RuntimeAttributes -> {Listable}, RuntimeOptions -> "Speed"]`
  (sometimes `{"Speed", "WarningMessages" -> False}`). Copy the options of the neighbouring compiled functions.
- A compiled function must not call another `CompiledFunction`: that compiles to `CompiledFunctionCall`, and the
  subkernels crash as soon as it is sent there with `DistributeDefinitions` (they relaunch in a loop, visible as a memory
  sawtooth). Write a shared numeric helper as a plain `Function` with unique local names, e.g. `CholeskySolve` in
  GeneralTools, and compile the callers with `CompilationOptions -> {"InlineExternalDefinitions" -> True}`. Check that
  `CompilePrint` shows no `MainEvaluate` and no `CompiledFunctionCall`, and test the parallel path with a few kernels.
- Keep arrays packed: `ToPackedArray@N@...`, and avoid mixing Integer and Real.
- Some functions return unpacked arrays without warning. `Chop` always unpacks, real or complex, even when nothing is
  chopped, and `N`, `Clip`, `Abs` and arithmetic after it do not repack. Repack right after it:
  `ToPackedArray[N@Chop@x]`, or `ToPackedArray[Chop@x, Complex]` for complex data (`N` does not unify the mixed
  Integer/Real/Complex that `Chop` leaves). Pack after `N`, never before: `N@ToPackedArray[x]` silently fails on
  mixed input and `N` does not pack. Everything downstream pays for an unpacked array, including every call to a compiled
  function, which has to repack it. In `DixonPhase` one unpacked `Chop` took 45% of the runtime.
- When optimizing, time each step first. A slow elementwise step (arithmetic, `Abs`, `Arg`) usually means unpacked
  input, so check `Developer`PackedArrayQ` on its inputs. Test data needs to be packed too: `N@Array[Boole[...]&, d]`
  is not packed, and timings on it are misleading.
- Built-in `MeanFilter` and `MedianFilter` on raw 3D arrays are 20–100x slower than on an `Image3D`. Use a box
  `ListConvolve` for the mean and `MedFilter` (GeneralTools) for the median. The image `MedianFilter` is only correct
  for values in 0–1, which is why `MedFilter` rescales. `GaussianFilter`, `TotalVariationFilter` and the
  morphological functions are fine on arrays.
- The sum of two `SparseArray`s can hold its values **out of voxel order**, so `["ExplicitValues"]` does not match
  `["ExplicitPositions"]` of another array with the same pattern, without any message. Rebuild it first:
  `SparseArray[sum]["ExplicitValues"]`. This is in the sparse path of `DataToVector` (GeneralTools), which feeds many
  fits and `RemoveMaskOverlaps`: it adds an offset so that zeros inside the mask stay stored, and subtracts it again.
  Wrong values after vectorizing: look there first. After a change there, check that
  `First@DataToVector[SparseArray[d], m]` equals `First@DataToVector[d, m]` for 3D and 4D data with zeros and negative
  values inside the mask.
- The standard parallel idiom is `fun = If[par, DistributeDefinitions[...]; ParallelMap, Map]`. For complete toolbox
  functions that read, write or register files, load the toolbox on the kernels with `PackageLoadParallel` (GeneralTools,
  private) and use `ParallelMap` with `DistributedContexts -> None`: the nii format is registered when the package loads. The link-based
  producer/consumer pool in `TrainSegmentationNetwork` is a bespoke exception, not a template.

## 11. Intentional designs, not bugs (do not "fix")

- `AugmentTrainingData` (SegmentationTools.wl): salt/pepper hard-coded to `1.`/`0.` (data is pre-scaled so
  Q99 = 1); only the last axis is flipped (left-right mirroring); scale range `{0.6, 1.6}` per axis. (Data now uses
  interpolation order 1 and the seg order 0.)
- `FiberTractography`: the serial branch builds one multi-valued interpolator and the parallel branch builds N depth-3
  ones (only depth-3 data gets the compact packed form, which is much cheaper to broadcast). The commented-out
  `vecInt = MakeInt[...]` in the parallel branch documents this on purpose.
- Pretraining (`AugmentMask`): `input = data(1-mask) + fill·mask`, `target = data·mask` (not dilated, which was
  tried and reverted); the `MakeBlockMask` `2*RandomReal[{0.1,0.5}]` factor; `FreezeEncoderDepth` is a contiguous
  cutoff.
- `PCADeNoise` (DenoiseTools.wl, Patch method): the z padding is filled with reversed slices from the **far** end, so every
  row in a patch has independent noise. A true mirror or zero padding biases sigma low.
  `PCADeNoiseRows` drops all-zero rows and skips a kernel with less than a quarter of data, for the same reason.
- `FindActC` (FasciculationTools.wl) is the published algorithm: zero samples are excluded and never flagged, the loop
  SD comes from the samples above `fr`·mean only. Do not merge the two selections (FasciculationTools.md §3, §8).
- MuscleBids: the Dixon gated-`If` branches (§4). Also the quirk lists of every code map (marked intentional), e.g.
  MuscleBidsTools.md §12, DixonTools.md Q13: ask before changing any of it.

## 12. Working with the user and testing

- **Treat proposals as drafts.** The user iterates, often redirecting a fix toward a cleaner shape (a parameter
  instead of `With`, gated `If`s instead of a new case). Offer the diff and expect a redirect. Do not defend the first
  version.
- **Verify semantics empirically before asserting them**, especially holding, evaluation order, `With`/`Block`
  capture, and what a pattern matches. The user pushes back with "are you sure". Answer with a small test:
  `wolframscript -file "<scratchpad>\test.wls"`, loading the dev package as in AGENTS.md ("Working in this repo"). Keep test
  scripts in the session scratchpad, not in the repo.
- The user debugs from live notebook output they paste in (including parallel-kernel prints). Trace the actual
  evaluation to find the mismatch instead of guessing from the error text.
- When fixing ordering or capture bugs, **trace every affected call site**. Do not patch only the reported symptom.
- **Keep test runs small.** Run one small probe first and check its output before anything bigger: an undefined value can
  make Mathematica run symbolically until the memory is full. One kernel at a time, `Parallelize -> False`,
  `$HistoryLength = 0`, `MemoryConstrained` around risky calls. Ask before a large run, and check that no test kernels
  are left.
- Compare old and new code in one kernel: run, `Unprotect` the package symbols, `Get` the file from `git show HEAD:...`,
  run again. Without the `Unprotect` the reload fails silently.
- Anything sent through `ParallelMap` or `DistributeDefinitions` also needs one small test with `LaunchKernels[2]`.
- Under `wolframscript`, `First[$CommandLine]` is not the kernel. Test `LinkLaunch[First[$CommandLine] <> " -wstp"]` code
  with `WolframKernel -noprompt -script test.wls` and write the results to a file (it has no console).
- Before `LinkLaunch`-based development, the front-end setting "Launch parallel kernels: At startup" must be off.
  Otherwise every launched sub-kernel spawns its own pool, and hundreds of processes appear.
