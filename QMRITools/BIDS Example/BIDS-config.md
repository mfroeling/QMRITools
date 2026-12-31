# Muscle BIDS Manual

**QMRITools**

Manual version: 2.4 · QMRITools version: 5.6 · Date: 2026-12-03 · Author: Martijn Froeling

This manual explains how to process a muscle MRI study with the Muscle BIDS pipeline of QMRITools: how to set up a study,
how to write the `config.json` file that drives the pipeline, how to run each step, and how to check the results. You do
not need to know Mathematica; every command is a line you copy into a notebook. If you are new, read
[Muscle BIDS in QMRITools](#muscle-bids-in-qmritools) first, with the [overview of the functions](#overview-of-the-functions), and then follow [A complete run, step by step](#a-complete-run-step-by-step).

The manual starts simple and becomes more detailed toward the end. The first chapters are enough for a first run. The
chapters on the config file explain every setting, and the appendix lists the settings that most studies never change.

## Contents

<!-- TOC -->
- [Muscle BIDS in QMRITools](#muscle-bids-in-qmritools)
  - [How it works, and why](#how-it-works-and-why)
  - [Overview of the functions](#overview-of-the-functions)
- [Before you start](#before-you-start)
- [Glossary](#glossary)
- [Setting up a study](#setting-up-a-study)
  - [The source data](#the-source-data)
  - [The study folder](#the-study-folder)
  - [Your config file](#your-config-file)
- [Running the pipeline](#running-the-pipeline)
  - [1. BidsDcmToNii](#1-bidsdcmtonii)
  - [2. MuscleBidsConvert](#2-musclebidsconvert)
  - [3. MuscleBidsProcess](#3-musclebidsprocess)
  - [4. MuscleBidsMerge](#4-musclebidsmerge)
  - [5. MuscleBidsSegment](#5-musclebidssegment)
  - [6. MuscleBidsTractography](#6-musclebidstractography)
  - [7. MuscleBidsAnalysis](#7-musclebidsanalysis)
- [A complete run, step by step](#a-complete-run-step-by-step)
  - [Folder layout after a run](#folder-layout-after-a-run)
  - [Starting from an example config](#starting-from-an-example-config)
- [The config file](#the-config-file)
  - [Writing the file (JSON)](#writing-the-file-json)
  - [The four sections](#the-four-sections)
  - [folders](#folders)
  - [conversion](#conversion)
- [Datasets: describing your scans](#datasets-describing-your-scans)
  - [A first dataset](#a-first-dataset)
  - [Data description keys](#data-description-keys)
  - [Dataset names and the Key](#dataset-names-and-the-key)
  - [How the output files are named](#how-the-output-files-are-named)
- [Processing, merging, segmentation and tractography](#processing-merging-segmentation-and-tractography)
  - [Process](#process)
  - [Merging](#merging)
  - [Segment](#segment)
  - [Tractography](#tractography)
  - [Per-subject settings](#per-subject-settings)
- [Analysis: the analysis section](#analysis-the-analysis-section)
  - [Minimal analysis example](#minimal-analysis-example)
  - [How the section is built](#how-the-section-is-built)
  - [Segmentation](#segmentation)
  - [Analysis](#analysis)
  - [Images](#images)
  - [Choosing the pictures: BidsOutputImages](#choosing-the-pictures-bidsoutputimages)
  - [Output: the Excel files](#output-the-excel-files)
  - [Nested analysis blocks](#nested-analysis-blocks)
- [Checking and viewing your study](#checking-and-viewing-your-study)
  - [ViewConfig](#viewconfig)
  - [SelectSubjects](#selectsubjects)
  - [ViewProtocolNames](#viewprotocolnames)
  - [CheckConfigLabels](#checkconfiglabels)
  - [CheckBidsOutput](#checkbidsoutput)
  - [CheckCustomConfigs](#checkcustomconfigs)
  - [MuscleBidsConfig and MuscleBidsCheck](#musclebidsconfig-and-musclebidscheck)
  - [ManageCheckFiles](#managecheckfiles)
  - [MuscleBidsReport](#musclebidsreport)
  - [MuscleBidsGUI](#musclebidsgui)
- [Running from the command line](#running-from-the-command-line)
  - [Before the first command](#before-the-first-command)
  - [Your first run](#your-first-run)
  - [The flags](#the-flags)
  - [Did it work?](#did-it-work)
  - [Several studies in one go](#several-studies-in-one-go)
  - [After a crash or a stop](#after-a-crash-or-a-stop)
- [When something goes wrong](#when-something-goes-wrong)
  - [Rerunning a step](#rerunning-a-step)
  - [Log](#log)
  - [Nothing happened: what to check](#nothing-happened-what-to-check)
- [Appendix: advanced settings](#appendix-advanced-settings)
  - [Default config](#default-config)
  - [Pipeline step options](#pipeline-step-options)
  - [Process options](#process-options)
  - [Merging options](#merging-options)
  - [Segment options](#segment-options)
  - [Tractography options](#tractography-options)
  - [Analysis options](#analysis-options)
<!-- /TOC -->

## Muscle BIDS in QMRITools

Muscle BIDS is the QMRITools way to organise and process muscle MRI studies. It follows the BIDS standard, a common folder and file naming scheme for neuroimaging data. For an introduction to BIDS, see <https://bids.neuroimaging.io/index.html>. For the full specification, see <https://bids-specification.readthedocs.io/en/stable/>. BIDS is described in Gorgolewski et al. 2016, Scientific Data, <https://doi.org/10.1038/sdata.2016.44>.

QMRITools puts all your data in one study folder. The pipeline then converts, processes, merges, segments and analyses the data in a fixed order, with one command per step. Each step writes its results into its own folder, so you can always see what was made and where.

How QMRITools names files and folders is described at <https://www.qmritools.com/bids/files_folders/>. The list of entities and suffixes is at <https://www.qmritools.com/bids/ents_suffs/>.

> **How to run a command (for people new to Mathematica)**
>
> You type commands in a Mathematica notebook and run them with **Shift+Enter**.
>
> 1. Open Mathematica and create a new notebook. Save it in your study folder, next to `config.json` (the file is explained in [The config file](#the-config-file); a starting file is in [Starting from an example config](#starting-from-an-example-config)).
> 2. Load QMRITools by typing ``Needs["QMRITools`"]`` and pressing Shift+Enter.
> 3. Set the study folder by typing `dir = NotebookDirectory[];` and pressing Shift+Enter.
> 4. Run a step by typing its command, for example `MuscleBidsProcess[dir, ProcessSubjects -> All]`, and pressing Shift+Enter.
>
> `ProcessSubjects -> All` runs the step for every subject. To run it for some subjects only, give their names as a list, using the folder names from your source data:
>
> `MuscleBidsProcess[dir, ProcessSubjects -> {"001", "002_2"}]`
>
> How subject names are written is explained in [The source data](#the-source-data).

### How it works, and why

The pipeline is built around one idea: every file has one fixed place and one fixed name, which is made from the subject, the session and the kind of scan. Because of this, no step needs a list of files from you. A step looks at the subject and the session, works out the name of the file it needs, and goes to get it. This is what makes it possible to run the same commands on a study of five subjects or of five hundred. It is also the reason for the rules on names: subject and session names may not contain hyphens, underscores, periods or spaces, because these characters are used to build the file names and to split them again.

You describe your study once, in the config file, and the same program is used for every study. The config says which scans you acquired, what they are called on the scanner, and what should be done with them. The link between your scans and the config is the protocol name that the scanner wrote into the data. A dataset in the config lists the protocol names that belong to it, and that is how the pipeline knows which files to pick up. For this reason the names in the config must match the names on the scanner exactly.

The steps form a chain. Each step reads the folder that the step before it wrote and writes into its own folder. Nothing is kept in memory in between: the folders on disk are the only thing the steps share. This has practical consequences. You can stop after any step and look at what it made, you can fix a problem and run only that step again, and you can run the next step a week later without anything from before still being open. The price is that a step relies on the names that the earlier steps gave to the files, so the folders and files should not be renamed by hand.

Every subject and session is handled on its own. If one subject fails, for example because a scan is missing, the step reports it and goes on with the next subject. New subjects can be added at any time and processed alone, and the subjects that are already done are not touched.

Processing takes time, so finished work is skipped. When a step has finished a subject, it writes a small check file next to the result. The next time the step runs, it finds that file and moves on. Running the whole chain again is therefore safe, and it only does the new work. The other side of this is that a step does not notice by itself that you changed the config. To redo a step, you delete its check files, and those of the later steps, because they depend on its results (see [Rerunning a step](#rerunning-a-step)).

![What every step does: it goes over the subjects and the datasets, skips what is done, and writes a check file and a log.](figures/step_loop.svg)

A study design can have exceptions. A subject can have its own small config file that changes the datasets for that subject only, for example when one participant was scanned with a different protocol (see [Per-subject settings](#per-subject-settings)). Use this for real exceptions. Every exception is something you have to keep track of, and the pipeline is at its best when there are few of them.

Automation only works when the data is consistent. The config holds one set of rules for the whole study, and the pipeline can only apply those rules to data that follows them. Think about the design before the first scan is acquired: choose the protocol names and the subject and session names, and keep them the same for all subjects and visits. This costs some time at the start. It saves much more later, because with inconsistent data you spend the time on exceptions and on repairing the data by hand instead. Most of the cases where "nothing happened" come from a mismatch between the config and the data, such as a label that does not match the protocol name, or a file that is not where the step expects it. Every subject has a log file for each step that says what was done. The check windows and the problem report exist to find these mismatches quickly.

### Overview of the functions

Everything in Muscle BIDS is a function that you can call from a notebook. The table lists them in the order in which you normally use them, from the whole study down to the single steps. Each name links to its section.

![The functions, grouped as in the tabs of MuscleBidsGUI.](figures/tools.svg)

| Stage | Function | What it is for |
| --- | --- | --- |
| **Everything in one window** | [`MuscleBidsGUI`](#musclebidsgui) | A window to run the steps and to look at the config and the checks. It uses the functions below. |
| **Set up and check the config** (before processing) | [`MuscleBidsConfig`](#musclebidsconfig-and-musclebidscheck) | The four tools below as tabs in one window. |
| | [`ViewConfig`](#viewconfig) | Shows the full config. |
| | [`CheckCustomConfigs`](#checkcustomconfigs) | Shows the subjects that have a [per-subject config](#per-subject-settings), what it changes, and whether the steps used it. |
| | [`CheckConfigLabels`](#checkconfiglabels) | Checks that the labels in the config are present in the data. |
| | [`ViewProtocolNames`](#viewprotocolnames) | Shows the protocol names that the scanner wrote into the data, to write the labels. |
| **Run the pipeline** (in this order) | [`BidsDcmToNii`](#1-bidsdcmtonii) | Converts the DICOM data to NIfTI. |
| | [`MuscleBidsConvert`](#2-musclebidsconvert) | Sorts and names the files in the BIDS way. |
| | [`MuscleBidsProcess`](#3-musclebidsprocess) | Calculates the parameter maps. |
| | [`MuscleBidsMerge`](#4-musclebidsmerge) | Joins the stacks and registers them to one space. |
| | [`MuscleBidsSegment`](#5-musclebidssegment) | Segments the muscles. |
| | [`MuscleBidsTractography`](#6-musclebidstractography) | Calculates the muscle fibre tracts. |
| | [`MuscleBidsAnalysis`](#7-musclebidsanalysis) | Makes the Excel sheets and images. |
| **Check the processing** (after or between steps) | [`MuscleBidsCheck`](#musclebidsconfig-and-musclebidscheck) | The tools below as tabs in one window, with the report. |
| | [`CheckBidsOutput`](#checkbidsoutput) | Checks that the converted files are present. |
| | [`ManageCheckFiles`](#managecheckfiles) | Shows which steps are finished for each subject, and removes finished marks to redo a step. |
| **Report** | [`MuscleBidsReport`](#musclebidsreport) | Writes the problems of one step, or of all steps, as a file. |

The normal order is the order of the table. You write the config and check it, you run the steps, you check what they made, and when you want an overview you make the report.

**The GUI is a convenience, not a requirement.** Everything that the GUI can do can also be done with the normal functions, and every function can be used without the GUI. The buttons of the **Run** tab start the same steps that you can type, and the **Config** and **Check** tabs are the functions `MuscleBidsConfig` and `MuscleBidsCheck`. The options that the GUI shows as checkboxes and menus are the same options that you give to the functions. This means that you can run a study from a script, on a computer without a screen, or in a notebook that you keep next to your data as a record of what you did. Use the GUI when you want the buttons, and the functions when you want to repeat or automate the work.

## Before you start

- **Wolfram Mathematica 15.0 or newer** with **QMRITools** installed (see <https://www.qmritools.com>). The converter dcm2niix and the segmentation networks come with QMRITools; you do not install them yourself.
- **Your scanner data in DICOM format**, one folder per subject (see [The source data](#the-source-data)).
- **A plain text editor** to write `config.json` (Notepad, VS Code; not Word).
- A folder for the study. In Mathematica, write folder paths with forward slashes, for example `C:/Data/MyStudy`.

## Glossary

| Term | Meaning |
| --- | --- |
| Study folder (`dir`) | The folder that holds `config.json` and the data folders. In the commands of this manual it is the variable `dir`. |
| Subject, session | One person, and one visit of that person. Folder names are `subject` or `subject_session`. |
| `ProcessSubjects` | The option that selects which subjects a step runs on: `All` or a list of names. |
| Protocol name | The name of a scan as set on the scanner. It is stored in the converted `.json` files and shown by `ViewProtocolNames`. |
| Dataset | One named entry in the `datasets` section of the config: a type of scan you want to process, for example the Dixon scans. |
| `Label` | In a dataset: the protocol name(s) of the scan(s) that belong to it. In the analysis, *muscle labels* are the numbers in a segmentation, and a label file links each number to a muscle name. |
| `Type`, `Suffix` | The kind of scan (`megre`, `dwi`, `mese`, ...) and a short word that marks the data in the file names (`dix`, `dti`, `t2`, ...). |
| `Class` | How several scans in one dataset belong together, for example as stacks. |
| Stack (chunk) | One part of a muscle group that is scanned separately because it does not fit in one field of view. The merge step joins them. |
| `Key` | The dataset name as it is used in file names and in `Target` lists. |
| `Target` | The name of one image, written as a list of parts, for example `["megre", "dix", "outph"]` (type, suffix, map). It starts with the dataset name when needed. |
| Map | An image calculated from the scans, for example fat fraction (`fatfr`) or water (`wat`). |
| Native space | The position and resolution of the scan itself, before registration. |
| Registration | Moving an image so that it lines up with another image. |
| Check file | A small file ending in `_check.json` that marks a step as finished for a subject, so the step is skipped next time. |
| IQR | Interquartile range: the spread of the values in a muscle, reported next to the median. |

## Setting up a study

A study folder holds your data and a configuration file. The configuration file tells QMRITools what data to expect, what to convert and how to process it. You can use the pipeline with existing data, but it works best when you plan the processing together with the study design. Consistent data and folder names make the automated processing much more reliable.

If your data is not well structured, converting it from DICOM to BIDS takes manual work. Once the data is in the BIDS structure, the pipeline usually runs without problems. When it crashes, the cause is most often a mistake in the configuration file.

### The source data

Your scanner exports data as DICOM files. Put each subject in its own folder inside the source data folder (`01_sourcedata`). Name each folder with one of these formats:

- `subjectName`
- `subjectName_sessionName`

If you do not add a session name, QMRITools uses session `001`.

Do not use hyphens (`-`), underscores (`_`), periods (`.`) or spaces in subject or session names. The underscore is only used to separate the subject from the session.

To see which subjects and sessions QMRITools will find, run `SelectSubjects[dir]`. It shows the folders in a list with checkboxes. Tick the ones you want and press "Copy selected list to clipboard". You can then paste the list as the value of `ProcessSubjects`.

### The study folder

The study folder `dir` contains these folders (the default names). QMRITools creates the ones it needs.

| Folder | Contents |
| --- | --- |
| `01_sourcedata` | The DICOM files from the scanner, one folder per subject and session |
| `02_rawdata` | Converted NIfTI files with BIDS names, sorted by subject and session |
| `03_derivatives` | Processed maps (for example fat fraction and diffusion maps), in the native space of the scan |
| `04_merged` | Joined and registered data, segmentations and tractography results |
| `05_analysis` | Excel sheets with the results per subject and one combined file for all subjects, plus per subject a `.json` that lists the settings, the QMRITools version and every file used (and `.wxf` files, Wolfram data files you can ignore) |

The file `config.json` goes in the root of the study folder, next to these folders. The folder names can be changed in
the config (see [folders](#folders)).

### Your config file

The file `config.json` describes your study: which scans you acquired (the `datasets`), and which results you want (the `analysis`). For a first study, start from the [minimal config](#minimal-config) or one of the [example configs](#starting-from-an-example-config). Every setting is explained in [The config file](#the-config-file) and the chapters after it. To look at the file in a readable form, run `ViewConfig[dir]`.

## Running the pipeline

The pipeline has seven steps. Run them in this order. Each step reads the folder that the step before it wrote.

![The seven steps and the folders they read and write. Segmentation and tractography are optional.](figures/pipeline.svg)

Every step is called the same way, with the study folder and the subjects to run on, for example
`MuscleBidsProcess[dir, ProcessSubjects -> All]`. All seven commands, in order and with the checks in between, are in
[A complete run, step by step](#a-complete-run-step-by-step). A finished subject is skipped the next time; see
[Rerunning a step](#rerunning-a-step). You can also run the steps from a window, with `MuscleBidsGUI[dir]` (see
[MuscleBidsGUI](#musclebidsgui)), or [from the command line](#running-from-the-command-line).

### 1. BidsDcmToNii

**Why:** your scanner data is in DICOM format. The later steps need NIfTI files, which this step makes with dcm2niix.
It writes them to the `raw` folder of each subject and session in `02_rawdata`. A subject whose `raw` folder already
has files is skipped.

### 2. MuscleBidsConvert

**Why:** the raw files do not yet say what they contain. This step uses the `Label` (protocol name) of each dataset in
your config to pick the files, gives them BIDS names, and sorts them into type folders such as `dix` (Dixon) and `dwi`
(diffusion). The `Label` must match the protocol name on the scanner exactly; `ViewProtocolNames` and
`CheckConfigLabels` show whether it does. By default the raw files are deleted after conversion.

### 3. MuscleBidsProcess

**Why:** this step fits the physical models to your images. It calculates, for example, fat fractions from Dixon data,
T2 values from multi-echo data and diffusion tensors from DTI data. These maps are the numbers you analyse later. They
are written to `03_derivatives`, still in the space of each scan.

### 4. MuscleBidsMerge

**Why:** a muscle group often does not fit in one field of view, so it is scanned in several parts (stacks). This step
joins the parts and moves all scans into one common space, so that the same muscle lines up in all images. Only
datasets with a `Merging` block in the config are merged.

### 5. MuscleBidsSegment

**Why:** the analysis needs to know which voxels belong to which muscle. This step draws the muscles with a neural
network, for datasets with a `Segment` block. If you have your own segmentations, skip this step and put your files in
the `seg` folder instead (see [Segment](#segment)).

### 6. MuscleBidsTractography

**Why:** diffusion data shows the direction of the muscle fibres. This step follows the fibres (tractography), for
datasets with a `Tractography` block. With a segmentation, it also splits the tracts per muscle and makes maps of them
(density, length, angle, seed density and curvature).

### 7. MuscleBidsAnalysis

**Why:** this is the final result. For each subject it measures the volume of every muscle and a summary value (usually
the median) in every map you choose in the config, and makes images. The results go to one Excel file per subject and
session in `05_analysis`, and to one file for all subjects, `All_<date>.xlsx`.

## A complete run, step by step

This is the recommended order, from a study folder with dicom data to the analysis sheets. Paste each numbered line into
its own cell of a notebook saved in the study folder and run it with Shift+Enter. The lines with a check do not change
anything; they show a wrong name in the config early, which is the most common problem.

```wolfram
Needs["QMRITools`"]
dir = NotebookDirectory[];   (* the folder with this notebook and config.json *)
subs = All;                  (* or a list, for example {"001_1", "002_1"} *)

(* 1  check: the config file *)       ViewConfig[dir]
(* 2  pick the subjects *)            SelectSubjects[dir]

(* 3  dicom to nifti *)               BidsDcmToNii[dir, ProcessSubjects -> subs]
(* 4  check: protocol names *)        ViewProtocolNames[dir, ProcessSubjects -> subs]
(* 5  check: labels in the config *)  CheckConfigLabels[dir, subs]
(* 6  nifti to BIDS names *)          MuscleBidsConvert[dir, ProcessSubjects -> subs]
(* 7  check: converted files *)       CheckBidsOutput[dir, "Convert", ProcessSubjects -> subs]

(* 8  fit the maps *)                 MuscleBidsProcess[dir, ProcessSubjects -> subs]
(* 9  merge the stacks *)             MuscleBidsMerge[dir, ProcessSubjects -> subs]
(* 10 segment the muscles *)          MuscleBidsSegment[dir, ProcessSubjects -> subs]
(* 11 follow the fibres *)            MuscleBidsTractography[dir, ProcessSubjects -> subs]
(* 12 make the Excel sheets *)        MuscleBidsAnalysis[dir, ProcessSubjects -> subs]
(* 13 check: all steps *)             MuscleBidsCheck[dir, ProcessSubjects -> subs]
```

Go on to the next step only when this is fine:

| Step | What you should see |
| --- | --- |
| 1 | Every dataset has the `Label`, `Type` and `Method` you expect. |
| 2 | Your subjects are in the list. Press **Copy selected list to clipboard** and paste it in place of `All`. |
| 3 | `02_rawdata/sub-x/ses-y/raw` has `.nii` and `.json` files. |
| 4 | No duplicate names in red, and every `Label` you need is in the list. |
| 5 | All rows say yes. For a missing row, correct the `Label` in `config.json` and press **Reload**. |
| 7 | All rows say yes. For a missing row, correct the `Label` and run step 6 again. |
| 8 to 11 | The tab of the step in `ManageCheckFiles` shows done. An `error` means that an input was missing. |
| 12 | `05_analysis` has `All_<date>.xlsx`. Open it and look at some values. |
| 13 | Nothing is red or missing. |

- **While you are still testing the config**, use `DeleteAfterConversion -> False` in step 6. This keeps the raw files, so
  you can convert again without repeating step 3.
- **Without an `Images` block in the config**, use `BidsOutputImages -> "None"` in steps 12 and 13. Only the sheets are
  then written.
- **New subjects, or a changed setting:** see [Rerunning a step](#rerunning-a-step).

### Folder layout after a run

With the [minimal config](#minimal-config) and one subject `001_1`, the study folder looks like this. Files are removed from `raw`
after conversion unless you use `DeleteAfterConversion -> False`.

```text
<study>/
  config.json
  01_sourcedata/                    dicom folders, copied from the scanner
    001_1/
  02_rawdata/
    DcmToNii_<date>.log             one log per BidsDcmToNii run
    sub-001/ses-1/
      raw/                          dcm2niix output, one file per echo (removed after conversion)
      dix/                          converted files, one 4D file (all echoes) per image type:
                                    sub-001_ses-1_stk-DIXON1_megre_dix.nii, _ph, _real, _imag, each with a .json
      sub-001_ses-1_BIDSConvert.log
  03_derivatives/sub-001/ses-1/dix/ fitted maps: sub-001_ses-1_stk-DIXON1_megre_dix_wat.nii, *_check.json
  04_merged/sub-001/ses-1/
    dix/                            merged maps: sub-001_ses-1_megre_dix_wat.nii
    seg/                            segmentation: sub-001_ses-1_seg_auto_megre_dix_outph.nii
  05_analysis/
    sub-001/ses-1/                  sub-001_ses-1.xlsx, .json and .wxf
    All_<date>.xlsx                 all subjects in one table
```

Most steps write `*_check.json` files, which is how the next run knows what is done. [ManageCheckFiles](#managecheckfiles) lists them.

### Starting from an example config

The folder `BIDS Example`, where this manual is also stored, has five configs. Each one shows a different part of the pipeline. Copy the one
closest to your study, then change the values for your scans.

| Config | Fits a study with |
| --- | --- |
| `config.json` | The basic study: Dixon, diffusion with tractography, T2 mapping and a TSE Dixon, with one analysis. Start here. |
| `motion_config.json` | Six stacks per scan that are joined, with Dixon, diffusion and T2 mapping. |
| `motor_config.json` | Several body regions (head, calf, body, shoulder) with the same scans. No `analysis` section yet. |
| `twitch_config.json` | Dixon data reconstructed by the scanner, and segmentation in 2D slices. No `analysis` section yet. |
| `boch_config.json` | Two analyses next to each other (`OS` and `US`). Its dataset names contain `_`, which you should avoid in your own config. |

#### Minimal config

This is the basic config with one dataset, the `Dixon` dataset of `config.json`, and the analysis for it. Copy it into
`config.json` in the study folder. The values you must change are listed below the block.

```json
{
	"folders": {
		"dicomData": "01_sourcedata",
		"rawData": "02_rawdata",
		"derivedData": "03_derivatives",
		"mergeData": "04_merged",
		"analysis": "05_analysis"
	},
	"datasets": {
		"Dixon": {
			"Label": ["DIXON-1", "DIXON-2", "DIXON-3", "DIXON-4", "DIXON-5", "DIXON-6"],
			"Class": "Stacks",
			"Type": "megre",
			"Suffix": "dix",
			"Process": {
				"Method": "Dixon"
			},
			"Merging": {
				"Overlap": 5,
				"Target": ["megre", "dix", "outph"],
				"Moving": "wat",
				"Process": ["wat", "fat", "inph", "outph", "watfr", "fatfr", "t2star"]
			},
			"Segment": {
				"Target": ["megre", "dix", "outph"],
				"Location": "Body"
			}
		}
	},
	"analysis": {
		"Segmentation": {
			"Type": ["seg", "auto", "megre", "dix", "outph"],
			"Labels": [799, "Body"]
		},
		"Analysis": {
			"Types": [
				["megre", "dix", ["watfr", "fatfr", "t2star"]]
			]
		}
	}
}
```

Change these values for your study:

| Key | Change it to | Why |
| --- | --- | --- |
| `datasets.Dixon.Label` | The exact protocol names from step 4. Keep one name per stack. | The pipeline finds each scan by its protocol name. |
| `datasets.Dixon.Class` | `"Stacks"` for a list of several Labels. Use `"Volume"` with one Label written as text. | Tells the pipeline how the Labels are combined. |
| `datasets.Dixon.Type` and `Process.Method` | `"megre"` or `"tse"` with `"Dixon"`, `"Dixon-B"`, `"Dixon-P"`, `"Dixon-S"` or `"Dixon-A"`; `"dwi"` with `"DTI"`; `"mese"` with `"EPGT2"` or `"Exp"`. | Selects the reconstruction. If you change `Type` or `Suffix`, change the lists that use them too (`Merging.Target`, `Segment.Target`, `analysis.Segmentation.Type`, `analysis.Analysis.Types`). |
| `datasets.Dixon.Segment.Location` | Keep `Body` (the default) for the full-body muscle model. | Selects the muscle segmentation model. Older region sets are listed in the appendix. |
| `analysis.Segmentation.Labels` | `[799, "Body"]` for the default `Body` location. | The number is the highest muscle label (bones are 800 and up and are not analysed). The word selects the muscle names. See [Segmentation](#segmentation). |

Also check `Merging.Overlap`. It is the number of slices that neighbouring stacks share. Use `0` if your stacks do not
overlap. Then the stacks are joined without motion correction between them. When the data files have a scanner
position (data converted with QMRITools 5.6 or later), the order of the stacks and their overlap come from that
position, and `Overlap` and `Reverse` are only used for older data. The log shows a line when your config says
something else. A stack with another slice thickness or voxel size than the other stacks of the same data is resampled
to the size of most stacks before joining, and the log names it.

## The config file

The config file tells QMRITools what data to expect, what to process, and where to put the results. It is a plain text file in JSON format, always named `config.json`, and it lives in your study folder. Each study has one main config file. You can open it in a readable view with `ViewConfig[dir]`, where `dir` is your study folder. `ViewConfig["default"]` shows all default values. They are also listed in [Default config](#default-config) in the appendix.

You can also place a `config.json` file in a single subject folder. It changes the datasets for that subject only. See [Per-subject settings](#per-subject-settings) for details.

### Writing the file (JSON)

JSON is a simple text format. The rules are few:

- Settings are written as `"name": value`, separated by commas, with **no comma after the last one**.
- `{ ... }` groups settings, `[ ... ]` is a list. Text is in double quotes (`"Dixon"`), numbers and `true`/`false` are not.
- Comments are not allowed.

`ViewConfig[dir]` shows the file as tables, so you can see whether it was read correctly.

### The four sections

The config file has four sections. You only write the sections you need. A key that you leave out gets its default
value, so a config file only has to contain what differs from the defaults.

| Section | What it is for | When you leave it out |
| --- | --- | --- |
| `folders` | The names of the folders that QMRITools creates and uses during processing. | Each folder that is left out gets its default name. |
| `conversion` | How DICOM files are converted to NIfTI files. | The default converter is used. |
| `datasets` | The data you want to process and how each type of data is handled. | No default. Every step except `BidsDcmToNii` needs it. |
| `analysis` | Which results are analysed and which images are made. | No default. Only `MuscleBidsAnalysis` needs it. |

### folders

The `folders` section sets the names of the five folders described in [The study folder](#the-study-folder). You do not
have to write this section.

| Key | Default | Used by |
| --- | --- | --- |
| `dicomData` | `01_sourcedata` | `BidsDcmToNii` |
| `rawData` | `02_rawdata` | `BidsDcmToNii`, `MuscleBidsConvert`, `MuscleBidsProcess` |
| `derivedData` | `03_derivatives` | `MuscleBidsProcess`, `MuscleBidsMerge` |
| `mergeData` | `04_merged` | `MuscleBidsMerge`, `MuscleBidsSegment`, `MuscleBidsTractography`, `MuscleBidsAnalysis` |
| `analysis` | `05_analysis` | `MuscleBidsAnalysis` |

Example, with a different name for the raw data folder only:

```json
"folders": {
  "rawData": "02_nifti"
}
```

All other folders keep their default names.

### conversion

The `conversion` section chooses the version of dcm2niix that converts your DICOM files to NIfTI, and how it groups images into files. dcm2niix is the free converter that QMRITools uses. Leave this section out unless the conversion fails.

| Key | What it is for | Default |
| --- | --- | --- |
| `Version` | Which dcm2niix version to use. See the list below. | `"Own"` on Windows, `1` on macOS |
| `MergeEchos` | `true` puts all images of one series into one file. Use `false` when Philips Dixon data is stored as one DICOM file per image (for example after a PACS or XNAT export): with `true` the real and imaginary echoes end up mixed in one file. With `false` every echo and image type gets its own file. If magnitude and phase end up in one file (its name ends in `_phMag`), the conversion of that scan is skipped and the log tells you to set `false`, empty the `raw` folder of that subject and run `BidsDcmToNii` again. | `true` |

Example:

```json
"conversion": {
  "Version": 1
}
```

Write the value `1` as a number and not as text (`"1"`). The text `"1"` is not a known version, so the conversion fails.

If you write a `conversion` section, include `Version`.

The values you can use depend on your system:

- On Windows: `"Own"` (the default) is the dcm2niix build that comes with QMRITools. If the conversion fails, try `1`, another build that comes with QMRITools. Older builds (`17`, `19`, `20`, `21`, `23`, `24`, `25`) are also available for data that needs them.
- On macOS: only `1` is available.

The `datasets` and `analysis` sections are explained in [Datasets](#datasets-describing-your-scans) and [Analysis](#analysis-the-analysis-section).

## Datasets: describing your scans

The `datasets` section tells the pipeline which scans to use and what to do with them. Each entry describes one acquisition (or a group of scans that belong together). The name you give the entry is its **dataset name**. The pipeline uses it to refer to that dataset in later steps.

Every dataset needs a description (what the scan is and where it lives). Later steps add their own blocks to the same entry: `Process` (turn the raw scan into maps), `Merging` (combine several pieces), `Segment` (draw muscle masks) and `Tractography` (fibre tracking). A step skips a dataset that has no block for it.

### A first dataset

```json
"datasets": {
  "DIXOS": {
    "Label": ["DIXON-1", "DIXON-2", "DIXON-3"],
    "Class": "Stacks",
    "Type": "megre",
    "Suffix": "dix",
    "Process": {
      "Method": "Dixon"
    }
  }
}
```

This reads three Dixon scans with the protocol names `DIXON-1`, `DIXON-2` and `DIXON-3`, and processes them with the `Dixon` method.

### Data description keys

| Key | What it is for | Default / allowed values |
| --- | --- | --- |
| `Label` | The protocol name(s) of the scan(s), as they appear in the converted `.json` files. After the DICOM conversion, `ViewProtocolNames` shows the names that exist and `CheckConfigLabels` checks that your labels are present. A leading `WIP ` is ignored. When several stacks share one protocol name, write the name once per stack, for example `["GRE Dixon", "GRE Dixon", "GRE Dixon"]`: the first is the series with the lowest series number, and so on. The stacks are then named `GREDixon1`, `GREDixon2`, ... If a subject has a different number of series with that name (for example a repeated scan), that dataset is not converted for that subject and the log says so. | A text (one scan) or a list of text (several scans). Required. |
| `Class` | How the scans in `Label` belong together. See the next section. | `"Volume"` (default). Also `"Volumes"`, `"Stacks"`, `"Chunks"`, `"Repetitions"`, `"Acquisitions"`. |
| `Type` | The kind of scan. It decides the folder the data is stored in and which methods you can use. | See the table below. Required. |
| `Suffix` | A short word that is added to the file name, so you can recognise the data. | Empty text by default. Use `"dix"` for Dixon data, `"t2"` for T2 mapping, `"dti"` for diffusion. |
| `Process` | How the raw scan is turned into maps. Its key `Method` is required. | See the method table below. Optional. |
| `Merging` | How this dataset is combined with others. Required if you want the merge step. | See [Merging](#merging). |
| `Segment`, `Tractography` | Muscle masks and fibre tracking on this dataset. | See [Segment](#segment) and [Tractography](#tractography). Optional. |

#### Class: how repeated scans are grouped

`Class` tells the pipeline how to treat the scans listed in `Label`. Think of it as "what are these scans to each other?" The class also gives the word that is put in front of the label in the file names (shown in brackets).

- **Volume** (default, `vol`): one scan, one protocol name. The `Label` is a single text, for example `"Label": "T1map"`.
- **Volumes** (`vol`): several diffusion scans that are joined into one dataset, for example a diffusion scan split into parts. The first label is used for the file name.
- **Stacks** (`stk`): several stacks (slabs) of the same body part, taken at different positions. They are merged later, using an overlap between neighbouring stacks.
- **Chunks** (`chunk`): like Stacks, but the file names use the word "chunk" instead of "stk".
- **Repetitions** (`rep`): the same scan done several times. Each label is one repetition.
- **Acquisitions** (`acq`): several separate acquisitions. Each label is kept as its own acquisition.

Example: three Dixon slabs taken at different positions:

```json
"Label": ["DIXON-1", "DIXON-2", "DIXON-3"],
"Class": "Stacks"
```

A single T1 map:

```json
"Label": "T1map",
"Class": "Volume"
```

For `Volume` you must give a single text. For every other class give a list, even with one item. If the combination is wrong, the dataset is skipped and the log reports a wrong data description.

#### Type and method

| `Type` | Stored in the folder | Converted and processed | `Process.Method` values |
| --- | --- | --- | --- |
| `megre`, `tse` | `dix` | yes | `Dixon`, `Dixon-S`, `Dixon-P`, `Dixon-B`, `Dixon-A` |
| `dwi` | `dwi` | yes | `DTI` |
| `mese` | `quant` | yes | `EPGT2`, `Exp` |
| `T1`, `T2`, `wT2` | `quant` | no | |
| `T1w`, `T1w-FS`, `T2w`, `T2w-FS` | `anat` | no | |

Use `megre` (or `tse`) for Dixon data. The types marked "no" are known to the pipeline for the folder name, but the pipeline does not convert or process them. Any other `Type` gives a warning and the folder `miss`.

### Dataset names and the `Key`

The dataset name is the text you give the entry, for example `"DIXOS"`. Use only letters and digits, for example `DIXOS` or `DIXUS`. Other characters can make the later steps fail.

The pipeline uses the dataset name as the `Key` in file names.

The `Key` is only used in file names when two or more datasets have the same `Type` and `Suffix`. Then:

- every dataset gets the key in the names of its merged files (for example `chunk-DIXOS` or `stk-DIXOS`), and
- every `Target` and `Segmentation` list should start with the key of the dataset you mean, for example `["DIXOS", "megre", "dix", "wat"]`.

If all `Type` and `Suffix` combinations are different, the file names have no key and you write `["megre", "dix", "wat"]`.

There is one exception: two datasets that store their data in the same folder must still be told apart. `megre` and `tse` datasets both use the folder `dix`, so a target for the `tse` dataset starts with its dataset name, for example `["TSE", "tse", "dix", "outph"]`. The file names still have no key.

A target without a key finds its dataset through the `Suffix`. Keep the `Suffix` of a Dixon dataset equal to its folder
name, `dix`.

Example of two datasets that need keys, because both are `megre` with the suffix `dix`:

```json
"datasets": {
  "DIXOS": {
    "Label": ["DIXON-OS-1", "DIXON-OS-2"],
    "Class": "Stacks",
    "Type": "megre",
    "Suffix": "dix"
  },
  "DIXUS": {
    "Label": ["DIXON-US-1", "DIXON-US-2"],
    "Class": "Stacks",
    "Type": "megre",
    "Suffix": "dix"
  }
}
```

### How the output files are named

The pipeline builds the file names from the data description. You only need to know the parts you can see in the output:

- The class word and the label are written at the front, for example `stk-DIXON1` for a Stacks label `DIXON-1` (the dash and underscore are removed from the label).
- The `Type` follows (`megre`, `dwi`, `mese`), then the `Suffix` (`dix`, `dti`, `t2`).
- The last part names the image, for example `real` for a raw Dixon image and `wat` for the water image after processing.

Example, one scan from a dataset with `Class` `"Stacks"` and `Label` `"DIXON-1"`, `Type` `megre` and `Suffix` `dix`:

```text
sub-1_ses-1_stk-DIXON1_megre_dix_real.nii
```

After merging, the label is replaced by the key, and only when there are duplicates, as described above:

```text
sub-1_ses-1_stk-DIXOS_megre_dix_wat.nii
```

Without duplicates the merged name has no key: `sub-1_ses-1_megre_dix_wat.nii`. The class word (`vol`, `stk`, `chunk`, `rep`, `acq`) is the one listed under Class.

dcm2niix writes one file per echo into `raw`. These files are only the input of the conversion. The converted data in
the type folders has one 4D file per image type, with all echoes in the fourth dimension: the magnitude, phase (`ph`),
real (`real`) and imaginary (`imag`) images each in their own file, and the echo times in its `.json`.

## Processing, merging, segmentation and tractography

Each dataset in `datasets` can have one block for every pipeline step after the conversion: `Process`, `Merging`, `Segment` and `Tractography`. A step only works on datasets that have its block, so you write just the blocks you need. Keys that most studies never change are listed in an *Advanced* table at the end of each block.

### Process

**Why:** the `Process` block tells the pipeline how to turn the converted scanner data of one dataset into useful maps, such as fat fraction, T2, or fractional anisotropy. Choose the `Method` that matches your acquisition. Without a `Method` no maps are calculated for the dataset (diffusion data is still denoised and registered), so nothing useful reaches the later steps (merging, segmentation, tractography, analysis).

**Defaults:** there is no default `Method`. You must set it. Every other key has a default that is listed in the tables below.

**Methods:**

| `Method` | Use it for | Output (examples of the suffixes you get) |
| --- | --- | --- |
| `Dixon` | Multi-echo gradient echo (Dixon) scans (`Type` `megre` or `tse`) stored as magnitude and phase, or real and imaginary, images per echo. QMRITools calculates the water and fat maps itself. With `Dixon` and `Dixon-A` the T2 of water and of each fat peak is fixed and only the extra decay T2' is fitted; `t2star` is then calculated from `t2prime` and the fat fraction. | `wat`, `fat`, `watfr`, `fatfr`, `t2star`, `r2star`, `t2prime`, `r2prime` (`Dixon`, `Dixon-A`), `inph`, `outph`, `snr` |
| `Dixon-B` | Like `Dixon`, but for data stored as one 4D file with all echoes. You give the echo times with `EchoTime`. | same as `Dixon` |
| `Dixon-P` | Dixon data that the scanner already reconstructed, as one 4D file or as separate files. | the maps listed in `Types` |
| `Dixon-S` | Dixon data that the scanner already reconstructed, as separate series. | the maps listed in `Types` |
| `Dixon-A` | **The method to use for all Dixon data**, from Philips and Siemens, converted with the `"Own"` dcm2niix (the default). It finds out by itself what each file holds: scanner maps (water, fat, in-phase, out-of-phase, and on Siemens also fat fraction, T2\* and goodness of fit) and the raw echoes (magnitude, phase, real, imaginary). When the raw echoes include phase or real and imaginary images, QMRITools calculates its own maps from them. Philips scanners sometimes store an echo with the opposite sign, which makes the fat fraction of the whole stack wrong. This is found and corrected automatically; the log and the `DixonFlippedEchos` field in the JSON list the corrected echoes. If a scan was repeated, the last one is used. The other Dixon methods are older ones for data from older dcm2niix versions; the log says "Dixon-A is advised" when your data would work with `Dixon-A`. | the scanner maps, or the QMRITools maps when the raw echoes are there. When a scan has both, the scanner maps are kept next to them with `scan` added to the name (`watscan`, `fatscan`, `inphscan`, `outphscan`, `watfrscan`, `fatfrscan`) for comparison. The `DixonSource` field in the JSON says which is which (`QMRITools` or `ScannerRecon`). Siemens scanner maps give `fatfr`, `watfr`, `t2star`, `r2star` and `gof` as well. |
| `DTI` | Diffusion-weighted images (`Type` `dwi`). Fits a diffusion tensor. | `s0`, `md`, `fa`, `rd`, `l1`, `l2`, `l3`, `tens`, `snr0` |
| `EPGT2` | Multi-echo spin echo T2 mapping (`Type` `mese`). Needs the RF pulse settings. The fat T2 is calibrated on the subcutaneous fat, which is described as 85% fat and 15% water, or 90% fat and 10% water with the `EPGFatModel` `"Jcoupling"`. `fatfr` is the lipid fraction, the same quantity Dixon gives, corrected for the slower T1 recovery of water at the scan's repetition time. The data are denoised and corrected for the noise floor first, which also gives a noise map and an SNR map. | `t2w`, `t2f`, `wat`, `fat`, `fatfr`, `b1`, `sig`, `snr`, and `t2scan` if the scan has a scanner T2 map |
| `Exp` | Simple T2 mapping (`Type` `mese`) with a single exponential fit, after the same denoising as `EPGT2`. | `t2`, `s0`, `sig`, `snr`, and `t2scan` if the scan has a scanner T2 map |

Some Philips T2 scans also store a T2 map that the scanner calculated. Convert finds this map by itself and `MuscleBidsProcess` writes it as `t2scan`, in ms. The scanner fits one T2 to water and fat together, so in fatty muscle the values are much higher than `t2w`. To use the map, add `"t2scan"` to `Merging.Process`. Subjects without the map are merged without it.

The full list of suffixes is at <https://www.qmritools.com/bids/ents_suffs/>.

**Keys:**

| Key | What it is for | Default / allowed values |
| --- | --- | --- |
| `Method` | Chooses the processing. | see the table above. Required |
| `Types` | For `Dixon-P`, `Dixon-S` and `Dixon-A`. Lists the scanner maps you want. Use a plain list when all maps are in one 4D file (`Dixon-P`), in the order of the volumes. Use a list of pairs `[map name, tag]` when each map is in its own file (`Dixon-P`, `Dixon-S`). The tag is the text that marks the map in the file name (`Dixon-P`) or in the series name (`Dixon-S`). | Required for `Dixon-P` and `Dixon-S`. Leave it out for `Dixon-A`: it then uses all scanner maps it finds. Example `["wat","fat","inph","outph"]` |
| `RicianCorrection` | For `DTI`. Magnitude images have a noise bias that raises low signals (high b-values), which is corrected after the denoising. Set it to `false` to skip this. | `true` |
| `GradientCorrection` | For `DTI`. Corrects the diffusion for the non-linear gradients of the scanner. Set it to the coil name. The scan needs an offset in its json file (written when the data is converted), otherwise no correction is done. | `false` (no correction). Example `"WA1"` |
| `IVIMCorrection` | For `DTI`. Removes the fast perfusion part of the signal before the tensor is fitted. | `true` |
| `Settings` | For `EPGT2`. The two RF pulses (excitation and refocusing) of your scan, each as `[name, flip angle in degrees, [gradient strength, duration, bandwidth]]`. Copy the values from your sequence protocol. You can also give just the two flip angles, `[90, 180]`; then the slice profile and `Shift` are not used. | Required for `EPGT2` |
| `Shift` | For `EPGT2` with pulse settings. Set to `true` to correct the fat signal for the chemical shift. The field strength is read from the scan (`MagneticFieldStrength` in the JSON file), 3 T if it is missing. | `false` |

A Dixon dataset only needs `"Process": {"Method": "Dixon"}`, as in [A first dataset](#a-first-dataset). The other
methods need a few more keys:

**Example (scanner reconstructed Dixon in one 4D file):**

```json
{
  "datasets": {
    "TSE": {
      "Label": ["TSE-1", "TSE-2", "TSE-3"],
      "Class": "Stacks",
      "Type": "tse",
      "Suffix": "dix",
      "Process": {
        "Method": "Dixon-P",
        "Types": ["wat", "inph", "outph", "fat"]
      }
    }
  }
}
```

**Example (diffusion):**

```json
{
  "datasets": {
    "DTI": {
      "Label": ["DTI-1", "DTI-2", "DTI-3"],
      "Class": "Stacks",
      "Type": "dwi",
      "Suffix": "dti",
      "Process": {
        "Method": "DTI",
        "GradientCorrection": "WA1"
      }
    }
  }
}
```

**Example (T2 mapping):**

```json
{
  "datasets": {
    "EPGT2": {
      "Label": ["T2-1", "T2-2", "T2-3"],
      "Class": "Stacks",
      "Type": "mese",
      "Suffix": "t2",
      "Process": {
        "Method": "EPGT2",
        "Settings": [
          ["sg_150_100_167", 90, [1.5991, 5.661, 538]],
          ["sinc_centre", 180, [1.3326, 2.9376, 340]]
        ],
        "Shift": true
      }
    }
  }
}
```

The `Settings` values in this example are the pulse settings of the example protocol. Use the values of your own scanner.

Rarely needed settings for this part: see [Process options](#process-options) in the appendix.

### Merging

**Why:** merging brings all the maps of one dataset into one common space, and joins the chunks of a scan into one volume. You need this so that maps from different scans can be compared, segmented and tracked together. The `Target` decides the space: every map is moved to the space (and resolution) of the target. A target is written as `[type, suffix, map]` of the image whose space you want. It can belong to another dataset (for example diffusion data moved to the Dixon space); that dataset must then be processed and merged first. A dataset without a `Merging` block is skipped in this step.

**Defaults:** there is no default `Target`, `Moving` or `Process`. You must set them. `Overlap` defaults to `0`.

**Keys:**

| Key | What it is for | Default / allowed values |
| --- | --- | --- |
| `Target` | The map that defines the common space, written like a file name: type, suffix and map name, for example `["megre","dix","outph"]`. | none. Required |
| `Moving` | The map of this dataset that is registered (aligned) to the target. Use one map name, for example `"wat"`. It must also be in `Process`. | none. Required |
| `Process` | The maps that you want to keep after merging. Only these maps are used in the later steps. Use the suffixes that the processing created, for example `["fat","watfr","snr"]`. | none. Required |
| `Overlap` | Number of slices that two chunks overlap. Set this to the real overlap of the acquisition. When it is above `0`, the overlapping slices are blended into one volume and the chunks are first aligned to each other. When it is `0`, the chunks are simply put after each other. When the files have a scanner position, the overlap is taken from the position instead, and this value is only used for older data. | `0`. Also `[overTarget, overNative]` |

**Example** (the `Merging` block of a Dixon dataset; the whole dataset is in the [minimal config](#minimal-config)):

```json
"Merging": {
  "Overlap": 5,
  "Target": ["megre", "dix", "outph"],
  "Moving": "wat",
  "Process": ["t2star", "r2star", "inph", "outph", "wat", "fat", "watfr", "fatfr", "snr"]
}
```

If the `Target` comes from another dataset, all maps are moved to the space of that target. The diffusion tensor (`tens`, and `fasc`) is the exception: it is aligned too, but keeps its own voxel size, so that its directions stay correct. The `fasc` map also stays 0 or 1, and is not blended where chunks overlap: each slice comes from one chunk, so fasciculations are not counted twice. A list `[overTarget, overNative]` for `Overlap` gives the overlap in slices for the target resolution and for these maps.

A map in the `Process` list that does not exist for all stacks is left out and the other maps are merged. The log then says `Not merged, files missing:` with the names, so check the log for spelling mistakes in the list. Without the `Target` or `Moving` map nothing is merged.

If the `Target` is a map of the same dataset (for example `outph` with `Moving` `wat`), the maps are already in the same space and are not registered. With `Motion` set to `true` the chunks are aligned to each other, with the first chunk as the reference.

The scanner position is only used when both the moving and the target data have one. When only one of them has it, for example older data converted with an earlier version, the config is used, the merged file gets no position, and the log asks you to convert all data the same way.

If two datasets have the same `Type` and `Suffix`, every `Target` starts with a dataset name; see [Dataset names and the `Key`](#dataset-names-and-the-key).

Rarely needed settings for this part: see [Merging options](#merging-options) in the appendix.

### Segment

**Why:** segmentation draws the outline of each muscle automatically. You need it for the per-muscle analysis and for tracking per muscle. Without a `Segment` block the dataset is not segmented. You can then add your own segmentation instead (see below).

**Defaults:** `Location` `"Body"`, `Dimensions` `"3D"`, `Device` `"CPU"`, `MirrorInference` `true`. `Target` has no default and you must set it.

**Keys:**

| Key | What it is for | Default / allowed values |
| --- | --- | --- |
| `Target` | The map the muscles are found on, written like a file name. The example uses the out-of-phase Dixon image. Give a list of lists to make one segmentation per map. It must be a map you kept in `Merging.Process`. | none. Required. Example `["megre","dix","outph"]` |
| `Location` | The part of the body to segment. Keep the default `"Body"`, the full-body muscle model. | `"Body"`. The other values are for rare cases, see [Segment options](#segment-options). |

**Example** (the `Segment` block of the Dixon dataset; `outph` must be in its `Merging.Process`):

```json
"Segment": {
  "Target": ["megre", "dix", "outph"],
  "Location": "Body"
}
```

The segmentation is made with a neural network and is saved with the name `seg_auto_<target>`, for example `seg_auto_megre_dix_outph`.

**MuscleMap next to the QMRITools networks:** set `Method` to a list to make more than one segmentation of the same map. Each is saved under its own name, so they do not replace each other:

```json
"Segment": {
  "Target": ["megre", "dix", "outph"],
  "Location": "Body",
  "Method": ["Automatic", "MuscleMap"]
}
```

This gives `seg_auto_megre_dix_outph` and `seg_musclemap_megre_dix_outph`. MuscleMap is a separate program that you install yourself (see <https://github.com/MuscleMap/MuscleMap>), in a conda environment named `MuscleMap`. Its muscle labels are converted to the QMRITools numbering, so the same `Segmentation.Labels` work in the analysis. To analyse the MuscleMap segmentation, use `["seg","musclemap","megre","dix","outph"]` where a later step asks for a segmentation. To analyse both, add the analysis entry twice with different keys, one for each segmentation.

**Your own segmentation:** leave out the `Segment` block and add your own file:

- A NIfTI file in the `seg` folder of the subject and session in the merged data (for example `04_merged/sub-001/ses-1/seg/`), named like the automatic one but with `man` instead of `auto`: `sub-001_ses-1_seg_man_megre_dix_outph.nii`.
- One whole-number label for each muscle (and each side), on the same voxel grid as the `Target` map of that subject.
- The label numbers must fit the labels you give to the analysis (`Segmentation.Labels`, for example `[799, "Body"]`), or you give the path to your own label file.

Then use `["seg","man","megre","dix","outph"]` where a later step asks for a segmentation.

Rarely needed settings for this part: see [Segment options](#segment-options) in the appendix.

### Tractography

**Why:** tractography follows the direction of the muscle fibres through the diffusion tensor and draws them as lines (tracts). The tracts can be split per muscle when you give a segmentation. You need this step only for `DTI` datasets.

**Defaults:** there are no defaults for `Target` and `Stopping`. You must set both. `Segmentation` is optional. The maps you use here must be listed in `Merging.Process` of the dataset, because tractography works on the merged data.

**Keys:**

| Key | What it is for | Default / allowed values |
| --- | --- | --- |
| `Target` | The tensor map to track on, normally the `tens` map of your `DTI` dataset. | none. Required. Example `["dwi","dti","tens"]` |
| `Stopping` | The rules that stop a tract. Each rule is a map and the allowed range `[min, max]`. A tract stops as soon as one rule is broken. Use this to keep the tracts inside the muscle. | none. Required. Example `[[["dwi","dti","fa"],[0.05,0.65]], [["dwi","dti","md"],[0.5,2.5]]]` |
| `Segmentation` | The segmentation used to split the tracts per muscle. Leave it out to track the whole volume without splitting. | not set. Example `["seg","auto","megre","dix","outph"]` |

**Example:**

```json
{
  "datasets": {
    "DTI": {
      "Label": ["DTI-1", "DTI-2", "DTI-3"],
      "Class": "Stacks",
      "Type": "dwi",
      "Suffix": "dti",
      "Process": {
        "Method": "DTI"
      },
      "Merging": {
        "Overlap": 5,
        "Target": ["megre", "dix", "wat"],
        "Moving": "s0",
        "Process": ["s0", "snr0", "fa", "md", "rd", "tens"]
      },
      "Tractography": {
        "Target": ["dwi", "dti", "tens"],
        "Segmentation": ["seg", "auto", "megre", "dix", "outph"],
        "Stopping": [
          [["dwi", "dti", "fa"], [0.05, 0.65]],
          [["dwi", "dti", "md"], [0.5, 2.5]]
        ]
      }
    }
  }
}
```

The `Segmentation` in this example is the one made for the Dixon dataset (see Segment). If `Segmentation` is not set, the whole volume is tracked, but the tracts are not split per muscle.

Rarely needed settings for this part: see [Tractography options](#tractography-options) in the appendix.

### Per-subject settings

**Why:** sometimes one subject or session needs different settings, for example a different overlap or a different segmentation location. You can change these for one subject without changing the main config for all subjects.

**How:** put a file named `config.json` in the folder of that subject in the source data folder, for example `01_sourcedata/001_1/config.json`. Its content is a patch on the `datasets` section of the main config. Use the dataset names as the top-level keys, and only write the keys you want to change. You do not need to copy the full config.

```json
{
  "DTI": {
    "Merging": {
      "Overlap": 3
    },
    "Tractography": {
      "Stopping": [
        [["dwi", "dti", "fa"], [0.05, 0.6]]
      ]
    }
  }
}
```

The settings are merged with the main config for this subject only. The keys in your file replace the main settings; a list (such as `Stopping` or `Label`) is replaced as a whole. Other keys of the same dataset keep their main values. A dataset name that is not in the main config is ignored, so check the spelling of the dataset names.

The file is copied with the data to the later folders as `sub-<subject>_ses-<session>_config.json`, so it applies to all the steps from the conversion to the tractography.

The analysis step uses only an `analysis` key in the same file. Its content is a patch on the `analysis` section of the main config and is merged the same way. For example, when the DTI and T2 segmentations of a subject failed, measure those maps in the Dixon segmentation:

```json
{
  "analysis": {
    "Segmentation": {
      "TypeSegmentation": {
        "dwi": ["seg", "auto", "megre", "dix", "outph"],
        "mese": ["seg", "auto", "megre", "dix", "outph"]
      }
    }
  }
}
```

A patch can only replace or add settings, not remove them, so point an entry at another segmentation instead of deleting it. The analysis reads the file in the merged data folder of the subject. The log shows `Using custom config` when a subject has one. A custom config only changes datasets that are in your study config; the log names any other dataset it ignores, so check it for typos. You can also name the file in the source folder this way, for example `sub-001_ses-2_config.json`; when both exist, `config.json` is used.

[CheckCustomConfigs](#checkcustomconfigs) shows which subjects have a per-subject config, what each one changes, and
whether every step used it.

## Analysis: the `analysis` section

The `analysis` section tells QMRITools which muscle values to measure and which pictures to make. It is the last step of the pipeline. It runs after your data is processed, merged and segmented, and it is started with `MuscleBidsAnalysis`.

The step writes:

- **Excel files (`.xlsx`)** with the values for each muscle, one file for each subject and session.
- **One combined Excel file**, named `All_<date>.xlsx`, with all subjects together.
- **Pictures (`.jpg`)** for quality control and presentations. You choose which ones with the `BidsOutputImages` option (see below).

All files go to the analysis folder (`05_analysis` by default).

### Minimal analysis example

This measures the fat fraction from your Dixon data and the `md`, `rd` and `fa` values from your diffusion data, one value set per muscle. It also makes one fat fraction picture.

```json
"analysis": {
  "Segmentation": {
    "Type": ["seg", "auto", "megre", "dix", "outph"],
    "Labels": [799, "Body"]
  },
  "Analysis": {
    "Types": [
      ["dwi", "dti", ["md", "rd", "fa"]],
      ["megre", "dix", ["fatfr"]]
    ]
  },
  "Images": {
    "Reference": ["megre", "dix", "wat"],
    "QuantImages": [
      [["megre", "dix", "fatfr"], "Lajolla", [0.0, 1.0], ["0", "100", "Fat Frac. [%]"]]
    ]
  }
}
```

### How the section is built

The section has three parts:

- **`Segmentation`**: which muscle mask to use, and which muscles it contains.
- **`Analysis`**: which values to measure inside each muscle.
- **`Images`**: which pictures to make.

You can use the section in two layouts:

- **Flat** (the example above): the three parts sit directly under `analysis`. The results are saved without a block name.
- **Nested**: `analysis` contains one or more named blocks, and each block has its own three parts. See "Nested analysis blocks" below.

### Segmentation

| Key | What it is for | Default / allowed values |
| --- | --- | --- |
| `Segmentation.Type` | The name parts of the segmentation file to measure in, for example `["seg", "auto", "megre", "dix", "outph"]`. | Required. No default. |
| `Segmentation.TypeSegmentation` | Optional. Measure some image types in their own segmentation, for example `{"dwi": ["seg", "auto", "dwi", "dti", "s0"], "mese": ["seg", "auto", "mese", "t2", "wat"]}`. Every entry of `Analysis.Types` whose name contains the image type (`dwi`, `megre`, `mese`) is measured in that segmentation, all others in `Type`. The muscle list, volume, cross-section and pictures always come from `Type`. | Not set: everything is measured in `Type`. If a muscle is missing in the other segmentation its cells are empty and the log tells which. If the file is missing or has another image size, the subject is skipped and the check file gets status `error`. |
| `Segmentation.Labels` | A number `n`, a word `what`, or both as `[n, what]`. The muscles are the labels up to `n`. Higher labels (bones and other structures) are not measured. `what` gives the muscle names. | Required. For the default `Body` location use `[799, "Body"]`. Other values: see the table below. |

Which `Labels` fits which `Segment.Location`. A number alone uses the names of `"Body"`. A word alone uses the number in
this table. Instead of a word you can give the path to your own label file (see [Analysis options](#analysis-options)),
which uses all labels of the segmentation. With any other word the muscles are named `Unknown`.

| `Segment.Location` | `Segmentation.Labels` | Muscles | Not analysed |
| --- | --- | --- | --- |
| `"Body"` (default) and the other names ending in `Body` | `[799, "Body"]` | labels 101 to 748 | 800 and up: bones and other structures, used for visualisation |
| `"Legs"`, `"LegsHip"`, `"UpperLegs"`, `"LowerLegs"`, `"Hip"` (older) | `[90, "Legs"]` | labels 1 to 90 | 101 and up: bones |
| `"Shoulder"` (older) | `[30, "Shoulder"]` | labels 1 to 30 | 101 and up: bones, vertebrae, ribs |
| `"Arm"` (older) | `[12, "Arm"]` | labels 1 to 12 | 21 and up: humerus |

If `Labels` does not fit the segmentation, for example `[90, "Legs"]` or `"Legs"` for a `Body` segmentation, or is not
a number, a word or both (for example `[1, 2]`), the analysis finds no muscle labels. It then skips that subject, writes a line in the log that tells which labels
the segmentation has, and writes a check file with status `error`. The other subjects go on. Correct the `Labels` and run
the analysis again; the subject is processed again because its check file is not `done`.

### Analysis

| Key | What it is for | Default / allowed values |
| --- | --- | --- |
| `Analysis.Types` | The values to measure. Each entry is a list: dataset, suffix, then one or more maps. The last item is a list, so one entry can give several maps. `["dwi", "dti", ["md", "rd", "fa"]]` gives `md`, `rd` and `fa`. | Required. |
| `Analysis.TractBased` | Maps that are measured only inside the tracts, not in the whole muscle. Use it for diffusion values along the fibres. A map must also be listed in `Types` to be used. | Optional. Needs the tract density map (`dwi_dti_trk_dens`) from the tractography step. |
| `Analysis.TractWeighting` | If `true`, the `TractBased` maps are averaged with the tract density as weight, so voxels with many tracts count more. | Default `false`. Put this key directly under `Analysis`. |
| `Analysis.MaskErosion` | If `true`, each muscle mask is made one voxel smaller at its edge. This leaves out edge voxels that mix muscle and fat or water. | Default `true`. Put this key directly under `Analysis`. An `Options` block inside `Analysis` is not read. |

Each map gives two columns in the Excel file: the value and a spread value. The name is made from the last two parts of the entry. For example, `dix` and `fatfr` give `dix_fatfr` and `dix_fatfr_IQR`. The value is the median inside the muscle and the spread value is the interquartile range (IQR). For the tract maps `trk_seed` and `trk_dens`, the value is the mean and the spread value is the standard deviation, but the column is still named `..._IQR`.

Two maps are scaled to friendlier units in the Excel file. Fat fraction (`dix_fatfr` and `t2_fatfr`) is shown in percent (stored `0` to `1`, shown `0` to `100`). T2* and T2' from Dixon (`dix_t2star`, `dix_t2prime`) are shown in ms. All other maps keep the units they have in the files.

### Images

| Key | What it is for | Default / allowed values |
| --- | --- | --- |
| `Images.Reference` | A map used to place the 2D slices in the same position for every subject, and as background for the segmentation pictures. | Needed for the quantitative and segmentation pictures. If the file is missing, those pictures are skipped. |
| `Images.QuantImages` | Pictures of your maps. Each entry is `[[type], colour, [min, max], [legend min, legend max, legend text]]`. | Only the type: black and white, automatic range, no legend. The type and colour: automatic range. Add `[min, max]` to set the range. |
| `Images.TractImages` | A 3D picture of the tracts. | Optional. Needs the tract picture file (`dwi_dti_trk_plot`) from the tractography step. |

In `QuantImages`, the `[min, max]` range is in the units of the map as it is stored. For fat fraction that is `0` to `1`. The legend text is only a label that is printed on the picture, so you can show `0` to `100` %. Without the fourth item there is no legend.

Without an `Images` block no pictures of your maps are made, and the segmentation pictures need `Images.Reference`. The segmentation pictures are made whenever a segmentation file exists and `BidsOutputImages` allows it. They are a 2D picture, a 3D picture (`_vol`) and a grid of slices (`_grid`).

### Choosing the pictures: `BidsOutputImages`

The option `BidsOutputImages` decides which pictures are made. It is set when you run the analysis:

```wolfram
MuscleBidsAnalysis[dir, BidsOutputImages -> "Quantitative"]
```

| Value | Pictures made |
| --- | --- |
| `"All"` | All pictures. This is the default. |
| `"Quantitative"` | Only the pictures of your maps (`QuantImages`). |
| `"Segmentation"` | Only the segmentation pictures. |
| `"Tractography"` | Only the tract picture (`TractImages`). |
| `"None"` | No pictures. Only the Excel files are made. |

### Output: the Excel files

There is one `.xlsx` file for each subject and session. It is saved in a folder for that subject and session inside the analysis folder. Each row is one muscle on one side.

| Column | What it contains |
| --- | --- |
| `subject`, `subjectID`, `session`, `sessionID` | The subject and session. |
| `type` | The block name. Only in nested blocks. |
| `muscle`, `muscleID` | The muscle name and its label number. |
| `side`, `sideID` | `Left`, `Right` or `Both`, with `1`, `2` or `3`. |
| `volume`, `cross` | The volume of the muscle in cm³ (ml), and its largest cross-section over the slices in cm². |
| `volume_F`, `cross_F` | Only with `UseFilter`: the volume and cross-section of the filtered part. |
| `dix_fatfr`, `dix_fatfr_IQR`, ... | One pair of columns for each map in `Types`. |
| `dix_fatfr_F`, `dix_fatfr_F_IQR`, ... | Only with `UseFilter`: the same pairs, measured only in the filtered part. |

**Empty cells and zeros.** One rule holds for every value in the table:

- A **number** means that the muscle was measured. This number can be `0`.
- An **empty cell** means that it could not be measured: the muscle is not in the segmentation used for that map, or
  fewer than 2 usable voxels are left. This can happen after `MaskErosion`, or when a muscle has no tracts.

Leave empty cells out when you calculate an average, do not replace them by 0. A muscle that is only just large enough
still gets a number, but that number is not reliable. Check the `volume` column for small muscles, or muscles that are
only partly in the scan, and decide for your study which ones to leave out.

In tables made before version 5.8.1 these values are `0` instead of empty. Run the analysis again to change this.

The combined file `All_<date>.xlsx` is in the same folder and holds the rows of all subjects.

Results that already exist are not calculated again. After you change the `analysis` section, delete the analysis
check files of the subjects (see [Rerunning a step](#rerunning-a-step)).

### Nested analysis blocks

Use a nested block when you want a separate Excel file and separate pictures for a different set of datasets, for example a second set of DTI data. Each block has a name. The name is added to the file names, so the blocks do not overwrite each other.

In a nested block, the first item of each list is the name of a dataset from the `datasets` section. This is only so when
the file names carry the dataset name, that is when two datasets have the same `Type` and `Suffix`. Otherwise the lists
are written as in a single analysis, without the dataset name, for example `["seg","auto","megre","dix","wat"]`. Nested
blocks are then a way to analyse the same data with two segmentations (`auto` and `musclemap`), or datasets on their own
grids (a GRE and a TSE Dixon), each in its own Excel file.

```json
"analysis": {
  "OS": {
    "Segmentation": {
      "Type": ["DIXOS", "seg", "auto", "megre", "dix", "outph"],
      "Labels": [799, "Body"]
    },
    "Analysis": {
      "Types": [
        ["DIXOS", "megre", "dix", ["fatfr", "t2star"]]
      ]
    },
    "Images": {
      "Reference": ["DIXOS", "megre", "dix", "wat"],
      "QuantImages": [
        [["DIXOS", "megre", "dix", "fatfr"], "Lajolla", [0.0, 1.0], ["0", "100", "Fat Frac. [%]"]]
      ]
    }
  }
}
```

Add one more block name next to `"OS"` to make a second set of results. Each block works on its own.

Rarely needed settings for this part: see [Analysis options](#analysis-options) in the appendix.

## Checking and viewing your study

Before and during processing, you can look at your study in a few windows. They show you what the pipeline sees, which
protocols are in your data, and which files have already been made. Nothing in these windows changes your data, except
`ManageCheckFiles`, which can delete check files, and `MuscleBidsGUI`, which runs the pipeline steps.
`MuscleBidsReport` only writes a report file.

What all the windows have in common:

- They take the study folder `dir`, set as in the box at the start of this manual.
- The option `ProcessSubjects` limits them to some subjects, as for the pipeline steps.
- They scan the study when they open. **Reload** scans again, for example after you changed the config or the data,
  and the time of the last scan is shown.
- Rows with a problem are red. **Only problems** hides the other rows. A table with more than 15 rows scrolls.
- If you ran the analysis with `BidsOutputImages -> "None"`, give the same option to the windows that show check files
  (`MuscleBidsCheck`, `ManageCheckFiles`, `MuscleBidsReport`). Otherwise they expect image check files that were never
  made.

Check files are explained in [Rerunning a step](#rerunning-a-step). Their status is `done`, `error` (an input was
missing), or for tractography `track` and `seg` (part of the way).

### ViewConfig

**Why:** to read your config file as tables, so you can see what each key is set to without opening the JSON file.

**When:** any time, for example after you edit `config.json`.

**What you see:** the sections of the config as tabs. Each tab is a table of keys and values. With a study folder, an extra
tab called `default` shows the built-in settings, so you can compare your config with them.

```wolfram
ViewConfig[dir]
```

To look at the built-in settings only, use:

```wolfram
ViewConfig["default"]
```

### SelectSubjects

**Why:** to pick subjects without typing their names. The names you pick are the names that `ProcessSubjects` and the
subject lists below expect.

**When:** before you run a step on only some subjects.

**What you see:** a list with all subject folders from your `01_sourcedata` folder. Click a subject to select or deselect
it. To select a range, click the first subject and then hold **Shift** and click the last one. Use **Select All** or
**Deselect All**, or **Copy selected list to clipboard** to paste the list into your code, for example
`{"001_1", "002_1"}`.

Use these folder names, not the `sub-...` names of the BIDS folders (see [The source data](#the-source-data)).

```wolfram
SelectSubjects[dir]
```

### ViewProtocolNames

**Why:** to see the names of the series that the scanner wrote. The `Label` values in your config must match these names
exactly.

**When:** after `BidsDcmToNii` has put the raw files in `02_rawdata`, and before you write or change labels.

**What you see:** one menu entry per subject and session. Each entry is a table with the series number and protocol name.
Red rows are duplicate protocol names: two series have the same name.

```wolfram
ViewProtocolNames[dir]
```

Only the folders in the config are needed, so this also works while you are still writing the labels.

### CheckConfigLabels

**Why:** to find out whether each `Label` in your config is really present in each session. A missing label means that
data will not be converted.

**When:** after `BidsDcmToNii`, because it reads the subjects from `02_rawdata`.

**What you see:** one menu entry per subject and session. Each row is a dataset, its label, and `yes` or `missing`. Red rows
are labels that were not found. A subject with a [per-subject config](#per-subject-settings) is checked with its own
labels.

```wolfram
CheckConfigLabels[dir]
```

To check only some subjects, give them as a second argument:

```wolfram
CheckConfigLabels[dir, {"001_1", "002_1"}]
```

### CheckBidsOutput

**Why:** to check that the converted files (the `.json` and `.nii` files of each label) are in the `02_rawdata` folder of
the subject after the conversion step.

**When:** after `MuscleBidsConvert`.

**What you see:** one menu entry per subject and session. Each row is a dataset, its label, the converted file, and `yes` or
`missing`. Red rows have no `.json` file (`no json found`), no matching `.nii` file (`missing`), or a `.json` file with
0 bytes (`json empty`, a conversion that stopped while writing), so that label was not converted correctly.
It only checks that the label was converted, not that every contrast of the dataset is complete. For a dataset of class
`Volumes`, which joins several labels into one file, only the first label is checked.

```wolfram
CheckBidsOutput[dir, "Convert"]
```

Only `"Convert"` is available as a step.

### CheckCustomConfigs

**Why:** to see which subjects have a [per-subject config](#per-subject-settings), what it changes, and whether the
pipeline picked it up.

**When:** after you add or edit a custom config, and before you run a step.

**What you see:** a menu of the subjects that have a [per-subject config](#per-subject-settings). Each entry is a
subject, and each row is one setting that the subject changes: the dataset, the setting (nested keys are joined with a
dot, for example `Merging.Overlap`), the value of the subject and the value in your study config. A dataset that is not
in your study config is marked `(not in config, ignored)`: the pipeline does not use it. A subject without a custom config is not listed.

A custom config starts in the source folder and every step copies it along with the data, so the pipeline keeps using the
same settings. The check compares these copies for each subject, from the source folder to `02_rawdata`, `03_derivatives`
and `04_merged`. A red row means that a later copy is `not copied` (the folder of that step exists but has no copy),
`unreadable`, or `differs from` the first copy. This normally means that the custom config was added or changed after
that step ran. Run the steps again for that subject (delete their check files first, see
[Rerunning a step](#rerunning-a-step)) so the new settings are used. Only subjects that already have a folder in
`02_rawdata` are listed. The same list is part of the report of `MuscleBidsReport`.

```wolfram
CheckCustomConfigs[dir]
```

### MuscleBidsConfig and MuscleBidsCheck

These two open several of the windows above as tabs, so you do not have to call each function (see the
[overview figure](#overview-of-the-functions)).

- `MuscleBidsConfig[dir]`, for writing and changing the config: **Full config** (`ViewConfig`, Reload reads the file
  again), **Custom config** (`CheckCustomConfigs`), **Config labels** (`CheckConfigLabels`) and **Protocol names** (`ViewProtocolNames`).
- `MuscleBidsCheck[dir]`, for what has been processed: **Convert output** (`CheckBidsOutput`), **Check files**
  (`ManageCheckFiles`) and **Report** (see [MuscleBidsReport](#musclebidsreport)).

```wolfram
MuscleBidsConfig[dir]
MuscleBidsCheck[dir, ProcessSubjects -> {"001_1"}]
```

### ManageCheckFiles

**Why:** to see which processing steps have already finished for each subject, and to delete their check files if you want
them run again.

**When:** when a step did not run and you want to know why, or when you want to force a step to run again.

**What you see:** one tab per processing step, listed on the left: **Process**, **Merge**, **Segment**, **Tractography** and **Analysis**. Each
tab lists the check files that the step expects for each subject, with a status (`done`, `track`, `seg` or `error`), the
version of QMRITools that made it, and the date. A file that does not exist yet is shown as `missing` in red, and a file
that cannot be read as `unreadable` in red. Within a step there is a subtab per data type, also on the left, and when there is more than
one data type, a last **All** subtab that lists all check files of that step together.

- Tick a file to select it (only existing files have a tick box), or use **Select all** and **Deselect all**.
- **Delete selected** removes the selected check files of that tab after you confirm. The next run of that step then
  processes that data again.
- **Reload** rescans the study. Use it after you add subjects or datasets.
- **Refresh status** reads the known check files again, without searching for new subjects or datasets. It is
  much faster than **Reload** on a large study. Use it after a step has run.

```wolfram
ManageCheckFiles[dir]
```

### MuscleBidsReport

**Why:** to get a list of everything that is wrong in your study, as a file you can read, print or send to a colleague,
without opening the windows above.

**When:** after a run, or before you hand over the study. It works from a script, so you can also call it without
opening any window. The **Report** tab of `MuscleBidsCheck` and `MuscleBidsGUI` does the same with buttons.

**What you get:** one file with the problems of one step or of all steps. The file starts with the study folder, the
date, the QMRITools version, the number of subjects and the datasets. Then comes a summary table with the number of
problems per step, and the problems themselves in tables. They are grouped by kind of problem:

| Kind | Meaning | Steps |
| --- | --- | --- |
| `error` | The step ran and wrote a check file with the status `error`, with its date | Process, Merge, Segment, Tractography, Analysis |
| `unreadable` | The check file exists but cannot be read | Process, Merge, Segment, Tractography, Analysis |
| `missing` | A label, a converted file or a check file that should exist is not there | Config labels, Convert, Process, Merge, Segment, Tractography, Analysis |
| `duplicate` | Two series have the same protocol name | Protocol names |
| `outdated` | A custom config of a subject was not copied to a later step, or differs from the first copy | Custom configs |

The `unreadable` kind also covers a custom config file that cannot be read. The report of **Custom configs** (and the
report of all steps) also has an information section, **Custom configs (n settings)**, that lists every setting that a
subject changes. This section is not counted as problems, and the header of the report shows how many subjects have a
custom config.

For a report of all steps the tables are grouped by kind first and then by step. For one step they are grouped by kind.
Each problem of a processing step and of Convert has the path of the log file of that subject (relative to the study
folder, when the file exists), because a check file with the status `error` does not say what went wrong. The reason is in that log.
A step that is not checked, for example because `config.json` cannot be read, is mentioned in the report and is never
reported as "No problems found".

```wolfram
(* All steps, as a pdf *)
MuscleBidsReport[dir, "All", FileNameJoin[{dir, "report.pdf"}]]

(* One step, as markdown *)
MuscleBidsReport[dir, "Merge", FileNameJoin[{dir, "report_merge.md"}]]
```

The steps are `"Protocol names"`, `"Config labels"`, `"Convert"`, `"Custom configs"`, `"Process"`, `"Merge"`, `"Segment"`,
`"Tractography"` and `"Analysis"`, or `"All"`. The extension of the file name selects the format, `.md` (markdown) or
`.pdf`. The folder of the file is made when it does not exist, and the function returns the path of the file, or `$Failed`
with a message (for example for a wrong step name or file extension).

The options are the same as for the windows: `ProcessSubjects` and `BidsOutputImages`.

```wolfram
MuscleBidsReport[dir, "All", FileNameJoin[{dir, "report.md"}], ProcessSubjects -> {"001_1", "002_1"}]
```

**The Report tab.** In `MuscleBidsCheck` and `MuscleBidsGUI` the **Report** tab has a choice of the format (`md` or
`pdf`), the output folder (with a **Browse** button; the study folder is the default), a button **Export all steps** and
one button per step. Each button scans the study again, so the report is current, and writes
`<study>_report_<step or all>_<date>.<md or pdf>` to the folder. The status line shows the file, and **Open** opens it.

### MuscleBidsGUI

**Why:** to run the pipeline steps from one window, without typing the commands, and to follow the progress.

**When:** when you want to run steps with the settings of your `config.json` and look at the checks in the same place.

**What you see:** a line with the study folder and, below it, four tabs. **Browse** selects the study folder, which is the
folder with your `config.json`, and **Recent studies** lists the last ten studies you opened. The **Run**, **Config** and **Check** tabs show the selection in one line at the top.

- **Subjects**: tick the subjects in the list, as in `SelectSubjects`. The list is leading: **All subjects** is ticked
  when every subject in the list is ticked, and goes out when you untick one. Ticking **All subjects** ticks the whole
  list, unticking it clears the list.
- **Run**: the steps are
  a table with a row per step: a checkbox to run it, the step name, the columns **Version check** (`VersionCheck`) and
  **Date check** (`BidsDateCheck`), and **Other options**: **Delete after conversion** (`DeleteAfterConversion`) for
  Convert, **Method** (`BidsTractographyMethod`) for Tractography and **Images** (`BidsOutputImages`) for Analysis. The
  options start at the default of the step. Tick the steps you want (the checkbox in the header ticks all) and press
  **Run selected steps**. The subjects and options are fixed when you confirm. Below are **Run 1** and **Run 2**, each with
  its subjects, a **Stop** button, the status (a line for each step that has finished, then a moving bar, the
  running step and when it started, the steps still waiting, and the subject it is working on), a **Log** with the last
  lines of the log file, and the **Messages** of all steps of the run. The status is updated every 5 seconds.
- **Config**: the same as `MuscleBidsConfig[dir]`: the full config, the custom configs, the config labels and the protocol
  names.
- **Check**: the same as `MuscleBidsCheck[dir]`: the convert output, the check files and the **Report** tab.

The **Config** and **Check** tabs do not scan the study when the window opens, so on a large study the window appears at
once. Open a subtab and press **Reload** to scan it the first time. Until then it says `Not scanned yet, press Reload`.
After a step has run, use **Refresh status** on the **Check files** subtab (see [ManageCheckFiles](#managecheckfiles)).

```wolfram
MuscleBidsGUI[]
MuscleBidsGUI[dir]
```

The first form opens the window without a study, so you can browse to it. The second form opens the study in `dir`. The
GUI opens in its own window. To show it in the notebook instead, use `MuscleBidsGUI[dir, BidsNewWindow -> False]`.

The ticked steps always run in the order of the pipeline, also when you ticked them in a different order, and one after
the other: the next step starts by itself when the step before it is done. Before anything starts, a dialog shows the
steps, the subjects and the things to be careful about: a step between the first and the last ticked step that is not
ticked (the later steps then use the output of that step that is already on disk), `DeleteAfterConversion` (the raw nii
files of dcm2niix are deleted) and `VersionCheck` (data of an older QMRITools version is processed again). Press
**Cancel** if this is not what you want.

**What runs where.** A kernel is the part of Mathematica that does the calculations. A kernel can do one thing at a time,
so the GUI uses separate ones and your notebook stays free:

| Kernel | What it does | When it stops |
| --- | --- | --- |
| Your notebook | your own work, the GUI does not use it | when you quit it |
| The GUI window | shows the tabs and the status, scans the study when you press **Reload** | when you close Mathematica |
| The run | does the ticked steps, one after the other | when the steps are done, or when you press **Stop** |

- **You can close the window while steps run (Windows).** The run is a separate program on your computer. It continues
  when you close the window, and also when you close Mathematica. Open the same study again to see how far it is.
- **On a Mac or Linux, keep the window open.** There the run can stop when you close Mathematica.
- **Do not turn off the computer or let it go to sleep.** The run then stops too.
- **Two runs at the same time.** While run 1 is active you can select other subjects and press **Run selected steps**
  again: this starts run 2. When one of them crashes, the other continues. The same subject cannot be in both runs. Each
  run uses its own memory and they share the processor, so two runs are not always faster than one.
- **The run uses more kernels.** Some steps start extra kernels to use all cores of your computer. They stop
  together with the run.

The run button is disabled while two runs are active. The state of a step is `Starting` or `Running`, then
`Done`, `Done with messages` (the step ended, but wrote warnings; read the **Messages**), `Failed` (the step could not
run, for example because the config could not be read), `Crashed` (the run stopped unexpectedly), or
`Stopped`. After `Done` or `Done with messages` the next step starts; after `Failed`, `Crashed` or `Stopped` the steps
still waiting are not run. **Stop** ends the running step and the steps still waiting of that run, after you confirm. For the steps
that use check files, the subjects that were not finished are processed again the next time you run the step, because a
step only writes its check file when a subject is finished.

The window always runs the steps on the folder you gave it, with the subject choice made in the **Run** tab. To use the
other options of a step, for example the `ProcessSubjects` of a script, call the step in a notebook instead.

## Running from the command line

**Why:** to process one or more studies without opening Mathematica, for example several studies in one night, or on a
computer without a screen. It does the same steps as `MuscleBidsGUI`. To pick subjects by hand and follow the progress,
the GUI is easier.

**When:** your `config.json` is finished and you have tested it on one subject.

### Before the first command

1. Install QMRITools, and WolframScript when the command `wolframscript` is not found (see
   <https://reference.wolfram.com/language/workflow/InstallWolframScript.html>).
2. Download `MuscleBids.wls` from the `scripts` folder of <https://github.com/mfroeling/QMRITools> and put it in a folder
   of your own, for example `D:\scripts`.
3. Open a terminal (on Windows: PowerShell) and go to that folder with `cd`. Always do this first.

> **Go to the folder of the script, do not type its full path.** When the full path has a space in it, for example
> `D:\my scripts\MuscleBids.wls`, wolframscript runs nothing and still reports success.

A study folder with a space in its name is fine between quotes. Do not end it with a backslash: `"D:\my study"`, not
`"D:\my study\"`.

### Your first run

Run these commands one by one. The first two only look and change nothing.

```text
cd D:\scripts
wolframscript -script MuscleBids.wls --dir "D:\my study" --list
wolframscript -script MuscleBids.wls --dir "D:\my study" --step All --subs 001_1 --dryrun
wolframscript -script MuscleBids.wls --dir "D:\my study" --step All --subs 001_1
```

1. `--list` shows the names of all subjects. Use these names, or the names of the dicom folders, after `--subs`.
2. `--dryrun` shows the subjects and how much each step has to do. For a new subject the later steps say `nothing found`,
   because the data still has to be converted.
3. Without `--dryrun` the steps run. A line shows each subject when it starts, and a summary follows at the end.

Without `--subs` all subjects are processed. Subjects that are finished are skipped, so you can use the same command again
when new subjects arrive.

### The flags

| Flag | Meaning |
| --- | --- |
| `--dir <folder>` | The study folder, with the `config.json`. Always needed. |
| `--step <steps>` | One or more of `DcmToNii Convert Process Merge Segment Tractography Analysis`, or `All`. They always run in this order. |
| `--subs <names>` | The subjects, with spaces in between. Without it: all subjects. A name without a session selects session `001`. |
| `--dryrun` | With `--step`: show what would be done, and stop. |
| `--list` | Show the names of the subjects, and stop. |
| `--check` | Show the number of problems per step. |
| `--report <file>` | Write the problem report, as `.md` or `.pdf`. Alone, or after the steps. |
| `--versioncheck` | Also redo results of an older QMRITools version (`VersionCheck -> True`). |
| `--nodatecheck` | Do not redo results when their input is newer (`BidsDateCheck -> False`). |
| `--keepraw` | Keep the raw files after Convert (`DeleteAfterConversion -> False`). |
| `--method <method>` | Tractography: `Full`, `Tractography` or `Segmentation`. |
| `--images <images>` | Analysis: `All`, `Quantitative`, `Segmentation`, `Tractography` or `None`. |
| `--help` | Show all flags. |

### Did it work?

Look at the last line. `MuscleBids finished, exit code 0` means that all is well. When this line is missing, the script did
not reach the end.

| Exit code | Meaning | What to do |
| --- | --- | --- |
| 0 | Done without problems | Nothing |
| 1 | A flag, a folder or a subject name is wrong. Nothing was run | Read the error line and correct the command |
| 2 | A step failed, and the later steps were not run | Read the messages and the log of that step |
| 3 | Done, but there were messages or problems, or the result could not be checked | Run `--report` to see which subjects |
| 4 | Nothing found to process | Check `--dir`, and whether the earlier steps were run |

Exit code 0 says that every file was made. It does not say that the values are right, so always look at the images and the
sheets. `DcmToNii` and `Convert` have no check files: use `--check` after them and look at the line `Convert`.

### Several studies in one go

Save this in the folder of `MuscleBids.wls` and change the study folders. It writes a `run.log` in each study and shows
which studies need a look. A problem in one study does not stop the next one.

**Windows**, save as `run.ps1` and start it with `powershell -ExecutionPolicy Bypass -File run.ps1`:

```powershell
$studies = "D:\studies\legs", "D:\studies\arms"
Set-Location $PSScriptRoot
foreach ($study in $studies) {
    $log = "$study\run.log"
    $global:LASTEXITCODE = -1
    wolframscript -script MuscleBids.wls --dir $study --step All *> $log
    $code = $LASTEXITCODE
    $finished = Select-String -Path $log -Pattern "MuscleBids finished" -Quiet
    if ($code -eq 0 -and $finished) { "OK     $study" } else { "CHECK  $study (exit code $code)" }
}
```

**Mac or Linux**, save as `run.sh` and start it with `bash run.sh`:

```bash
cd "$(dirname "$0")"
for study in "/data/legs" "/data/arms"; do
    log="$study/run.log"
    wolframscript -script MuscleBids.wls --dir "$study" --step All > "$log" 2>&1 < /dev/null
    code=$?
    if [ $code -eq 0 ] && grep -q "MuscleBids finished" "$log"; then
        echo "OK     $study"
    else
        echo "CHECK  $study (exit code $code)"
    fi
done
```

### After a crash or a stop

Press Ctrl+C to stop a run. Afterwards, or after a crash, run the same command again: Process, Merge, Segment, Tractography
and Analysis continue with what was not finished. When it stopped during `DcmToNii`, first empty the `raw` folder of the
last subject in `02_rawdata`, because a `raw` folder with files is skipped.

Do not process the same subject in two runs at the same time, also not once in the GUI and once in a script. Both would
write the same files.

## When something goes wrong

### Rerunning a step

When a step has finished a subject, it writes a small file that ends in `_check.json` next to its output. Before a step
starts on a subject, it looks for this file, and if it says `done`, the subject is skipped. This is why running the
pipeline twice does not repeat the work, and also why a changed `config.json` is not used by itself.

To run a step again for a subject, use one of these:

1. **Delete the check files** of the step **and of all later steps**, because they depend on its results. Open
   `ManageCheckFiles`, select the files and click **Delete selected**, or delete the `*_check.json` files in your file
   browser. Then run those steps again.
2. **Use `VersionCheck -> True`** after you update QMRITools. Finished data is then processed again if it was made with
   an older version. The default, `False`, skips finished data whichever version made it.

```wolfram
MuscleBidsProcess[dir, VersionCheck -> True]
```

The two conversion steps have no check files and no `VersionCheck`:

- `BidsDcmToNii` skips a subject when its `raw` folder is not empty. To convert again, empty the `raw` folder of the
  subject and session (`02_rawdata/sub-.../ses-.../raw`).
- `MuscleBidsConvert` converts every raw file it finds. By default (`DeleteAfterConversion -> True`) it deletes the raw
  files after converting them, so a second run finds nothing to do.

When new subjects arrive, run the steps with `ProcessSubjects` set to the new subjects only.

The steps also compare the dates in the check files, so a later step does not build on results that are out of date:

- **A step redoes a subject by itself** when one of its inputs was finished after its own result. If you rerun the
  merge, the next segmentation, tractography and analysis runs redo that subject without deleting anything.
- **A step skips a subject** when its input is itself out of date, for example when processing was redone but the
  merge failed. The log then says "the input is outdated", and the check file of the step says `error`. Run the
  earlier step again (here the merge), and the later steps then run normally.
- Older results are fine as long as nothing before them was redone, so you can keep earlier steps and redo only the
  later ones.

### Log

The pipeline writes what it does to a log while it runs, and opens the log window when a step starts. Each subject and
step also has a `.log` file in its output folder (for example `sub-001_ses-1_BIDSProcess.log`). If you closed the log
window, open it again with:

```wolfram
ShowLog[]
```

### Nothing happened: what to check

Use this list when a step did nothing, or skipped a subject you expected to be processed.

- **A label does not match the protocol name.** Open `ViewProtocolNames` and `CheckConfigLabels`. A missing label is red.
  Copy the protocol name exactly, including capitals and spaces, into `Label`.
- **Two series have the same protocol name.** Duplicates are red in `ViewProtocolNames`. Check the series numbers.
- **The raw files are missing.** Open `CheckBidsOutput`. A label with `missing` or `no json found` was not converted. Check
  that the subject is in `02_rawdata` and that `BidsDcmToNii` ran.
- **A converted `.json` file is empty.** `CheckBidsOutput` shows `json empty` when the `.json` of a label has 0 bytes. This
  happens when `MuscleBidsConvert` stopped while it wrote the file (the end of the `BIDSConvert.log` of the subject shows
  where). Delete the empty `.json` and its `.nii` file, and convert the subject again. This needs the raw files, so
  check that they are still in the `raw` folder (`DeleteAfterConversion -> True` removes them after a conversion).
- **The subject name in `ProcessSubjects` does not match.** If no subject matches, nothing is processed and no error is
  shown (the views show "No subjects found"). Use the folder names from `SelectSubjects`.
- **A custom config is not used.** A subject with its own `config.json` that you added or changed after a step ran keeps the old
  settings in that step. Run `CheckCustomConfigs`: a red row (`not copied` or `differs from`)
  shows where the copy of the config is wrong. Delete the check files of that subject and run the steps again.
- **An old check file is still there.** Open `ManageCheckFiles`. A `done` file makes the step skip that subject. Delete it
  to run the step again.
- **The config has an error.** If `config.json` cannot be found or read, the views use the default folder names and show
  no datasets. Datasets that fail the config check are left out. Open `ViewConfig` to check the file.
- **A dataset has no `Label`.** Such a dataset gives no rows in `CheckConfigLabels` and `CheckBidsOutput`.
- **A file name does not match.** Most "nothing happened" cases are this: the step looks for a file with a specific name,
  and that file is not on disk. Set ``QMRITools`$Debug = "Bids"`` to print the expected path, compare it with the
  files in the folder, then set it back to `False`.

## Appendix: advanced settings

These settings are rarely needed. The defaults suit most studies. They are grouped by the part of the manual they belong to.

### Default config

Every key you leave out of `config.json` gets the value below. The blocks `Process`, `Merging`, `Segment`, `Tractography` and `Analysis` are the defaults of the blocks with the same name in a dataset (or in `analysis`). In the notebook, `ViewConfig["default"]` shows the same values.

```json
{
  "folders": {
    "dicomData": "01_sourcedata",
    "rawData": "02_rawdata",
    "derivedData": "03_derivatives",
    "mergeData": "04_merged",
    "analysis": "05_analysis"
  },
  "conversion": {
    "Version": "Own"
  },
  "Process": {
    "Masking": 5,
    "MaskComponents": 2,
    "FlipPermute": [[1, 1, 1], ["x", "y", "z"]],
    "RicianCorrection": true,
    "RegistrationDimension": "3D",
    "RegistrationMethod": "bspline",
    "SplitRegistration": false,
    "AnisotropicFilter": true,
    "IVIMCorrection": true,
    "GradientCorrection": false,
    "FasciculationDetection": false,
    "FasciculationBvalue": 0,
    "DixonFixT2": true,
    "DixonGraphCut": 3,
    "DixonBipolar": true,
    "DixonPrecessions": 1,
    "DixonUnwrapSplit": true,
    "DixonPhaseCorrection": false,
    "DixonFixBonds": false,
    "DixonFatShift": false,
    "EPGFatModel": "EPG",
    "EPGCalibrate": true,
    "EPGFatT2": "Automatic",
    "EPGB1Range": [0.3, 1.0],
    "EPGExchange": false,
    "EPGPulseRelaxation": false
  },
  "Merging": {
    "Overlap": 0,
    "Padding": 0,
    "Motion": true,
    "Reverse": false,
    "SplitRegistration": true
  },
  "Segment": {
    "Device": "CPU",
    "Dimensions": "3D",
    "Location": "Body",
    "MirrorInference": true
  },
  "Tractography": {
    "FlipPermute": [[1, 1, 1], ["x", "y", "z"]],
    "TractLength": [15, 500],
    "TractAngle": 25,
    "TractSeed": 0.66,
    "TractStep": "Automatic",
    "TractMethod": "RK4",
    "TractInterpolation": 0,
    "SegmentLength": [15, 500],
    "BoneLabel": "Body",
    "HarmonicDenoise": false
  },
  "Analysis": {
    "MaskErosion": true,
    "TractWeighting": false,
    "UseFilter": "None"
  }
}
```

Notes:

- `conversion.Version` is `"Own"` on Windows and `1` on macOS.
- `Segment` also has the settings `VoxSize` and `Method`. They are not written in the default config, so they are left out above. Without `Method` the segmentation uses `"Automatic"`.
- Settings without a default (`Label`, `Type`, `Suffix`, `Process.Method`, `Merging.Target`, `Merging.Moving`, `Merging.Process`, `Segment.Target`, `Tractography.Target`, `Tractography.Stopping`, `Settings` for `EPGT2`) must be written in your config. This section is only a reference: do not copy it as your `config.json`, because the blocks belong inside the datasets.

### Pipeline step options

| Option | Step | What it is for | Default / allowed values |
| --- | --- | --- | --- |
| `DeleteAfterConversion` | `MuscleBidsConvert` | Delete the raw files after they are converted. Use `False` to keep them. | `True`; `True` or `False` |
| `BidsTractographyMethod` | `MuscleBidsTractography` | Run only the tracking, or only the splitting of the tracts per muscle (needs an existing tract file). | `"Full"`; `"Full"`, `"Tractography"` or `"Segmentation"` |
| `BidsOutputImages` | `MuscleBidsAnalysis` | Which images to make; see [Choosing the pictures](#choosing-the-pictures-bidsoutputimages). | `"All"` |
| `BidsShowLog` | all seven steps | Open the log window while the step runs. | `False`; `True` or `False` |

For example, to keep the raw files:

```wolfram
MuscleBidsConvert[dir, ProcessSubjects -> All, DeleteAfterConversion -> False]
```

### Process options

Change these only when the defaults do not fit your data.

| Key | What it is for | Default / allowed values |
| --- | --- | --- |
| `EchoTime` | Echo times in ms. `Dixon-B` needs `[first echo, echo spacing]`. `Dixon-A` normally reads the echo times from the scan. Some older Philips scans store the same echo time for all echoes after the first. Convert then skips these echoes and the log asks for `EchoTime`: give the echo spacing from your scan protocol, for example `0.76`. The first echo is still read from the scan. For `mese` scans (`EPGT2`, `Exp`) a single number is the echo spacing (the first echo equals the spacing). Giving it for a `mese` scan means the data is read as one 4D file, so use it only when the echo times are not stored correctly in the scan. This only applies to data converted with an older `dcm2niix`. The `dcm2niix` that comes with QMRITools writes one file per echo with the echo times in the json files, so the setting is then ignored (and the log says so). | none |
| `Masking` | Threshold for the mask that removes the background. Used by `DTI`, `EPGT2` and `Exp`. | `5` |
| `MaskComponents` | The number of separate objects the mask keeps; smaller pieces are removed. `2` keeps both legs. Use `1` for a single leg, an arm or a shoulder. Used by all methods that make a mask. | `2` |
| `FlipPermute` | For `DTI`. Flips or swaps the axes of the gradient directions to match your scanner. Format `[[flipX, flipY, flipZ], [axis1, axis2, axis3]]`, with flips `1` or `-1`. | `[[1,1,1],["x","y","z"]]` |
| `RegistrationDimension` | For `DTI`. `"2D"` registers each slice on its own (for example for cardiac data) and turns off `SplitRegistration`. | `"3D"` |
| `RegistrationMethod` | For `DTI`. The method used to correct motion and distortions between the diffusion volumes. | `"bspline"`. Also `"translation"`, `"rigid"`, `"affine"` |
| `SplitRegistration` | For `DTI`. Registers the left and right side of the muscle separately. | `false` |
| `FasciculationDetection` | For `DTI`. Also detects fasciculations (spontaneous muscle twitches) in the diffusion data and adds the `fasc`, `fascm` and `norm` maps. | `false` |
| `FasciculationBvalue` | For `DTI` with `FasciculationDetection`. Only diffusion volumes with at least this b-value are used for the detection, so the `fasc`, `fascm` and `norm` maps have that many volumes. | `0` (all volumes) |
| `AnisotropicFilter` | For `DTI`. Smooths the registered diffusion data along the muscle fibres before the tensor is fitted. Set to `false` to fit the tensor on the unsmoothed data. | `true` |
| `DixonFixT2` | For `Dixon-A`. With `true` the water and fat T2 are fixed and the fit gives R2′, the part of R2\* that comes from field differences. The maps `t2prime` and `r2prime` are added, and `t2star` and `r2star` include the water and fat T2 again. With `false` the fit gives R2\* directly and there are no `t2prime` and `r2prime` maps. | `true` |
| `DixonGraphCut` | For `Dixon-A`. Corrects local water-fat swaps in the starting field map, in blocks of this many voxels. Set to `false` to turn it off, for example when a subject shows swaps that were not there without it. | `3` |
| `DixonBipolar` | For `Dixon` and `Dixon-A`. Set to `false` when all echoes are read out in the same direction, for example when the scanner measures every echo in its own acquisition (multi-acquisition). Leave it at `true` for scans that read the echoes one after the other in alternating direction. A wrong setting can swap water and fat in part of a leg. | `true` |
| `DixonPrecessions` | For `Dixon-A` and `Dixon-B`. The direction in which the fat signal rotates, which depends on the scanner. Use `-1` when the log or the output JSON says the precession check fits better with the opposite direction. | `1`; `1` or `-1` |
| `DixonUnwrapSplit` | For `Dixon-B`. With `true` the left and right leg are unwrapped separately, which needs two legs in the image. Set to `false` for a single limb (an arm or one leg); otherwise the log shows `FindMiddle: could not find the center` and the limb is cut in two. | `true` |
| `DixonPhaseCorrection` | For `Dixon-A`. Removes a small phase error of the scanner (eddy currents of the readout) that the Dixon fit cannot describe and that can give a left-right difference in fat fraction. The error is measured in each scan from the lean muscle, as one smooth field over the whole scan, and removed during the fit. When less than 5% of the body in a scan is lean muscle, as in very fatty muscle, it cannot be measured and is skipped; the log then says `Echo phase correction skipped`. Adds the map `phcal`. Use `true` or `false`, or `1`, `2` or `3` to set how flexible the field is (straight, curved, or more curved; `true` is `2`). Needs at least 6 echoes; with 6 echoes it works without `DixonFixBonds`. | `false` |
| `DixonFixBonds` | For `Dixon-A` with more than 6 echoes. In muscle with little fat the fat composition (double bonds) cannot be fitted reliably, so there it is fixed to the value of the subject's own fat. Fat and muscle with much fat keep the fitted value. Use `true`, or `[0.85, [0.2, 0.4]]`: the fat fraction above which the subject's fat value is measured, and the range in which the fixed value changes into the fitted one. `dbond` is then the fitted map and `dbondw` the map that was used. Best used together with `DixonPhaseCorrection`. | `false` |
| `DixonFatShift` | For `Dixon-A` with at least 6 echoes. The signal of fat between the muscle fibres has a slightly different frequency, which depends on the angle of the fibres to the scanner's magnetic field. Without a correction this gives an error in the fat fraction, mostly between about 10% and 60% fat. With `true` this shift is measured, smoothed and included in the fit. Adds the map `fatsh` in ppm (positive is towards water). Where there is almost no fat or almost no water the shift cannot be measured, there the map is filled in from the surroundings. The Dixon fit itself takes about two and a half times as long, or about six times as long together with `DixonPhaseCorrection`, because the shift and the phase error of the scanner are then measured in turns. Use the same setting for a whole study. Data that is already processed is not redone after a change. To make a picture of the map use `[["megre", "dix", "fatsh"], "Icefire", [-0.3, 0.3], ["-0.3", "0.3", "Fat shift [ppm]"]]` in `QuantImages`. | `false` |
| `EPGFatModel` | For `EPGT2`. How the fat signal is described. `"EPG"` uses one fat signal. `"Jcoupling"` uses all fat signals and how they influence each other (J-coupling), which gives a better water T2 in muscle with much fat. It needs the pulses in `Settings` and `Shift` set to `true`, and takes a few minutes extra once per protocol. The fat T2 (`t2f`) reads higher with `"Jcoupling"`, so use the same model for a whole study. Data that is already processed is not redone after a change. | `"EPG"`; `"EPG"` or `"Jcoupling"` |
| `EPGCalibrate` | For `EPGT2`. Measures the fat T2 in the subcutaneous fat of each scan. Set to `false` to use a fixed fat T2 (`EPGFatT2`) instead, for example when there is too little subcutaneous fat. | `true` |
| `EPGFatT2` | For `EPGT2` with `EPGCalibrate` set to `false`. The fixed fat T2 in ms. `"Automatic"` uses 160 for the `EPGFatModel` `"EPG"` and 220 for `"Jcoupling"`. | `"Automatic"` |
| `EPGB1Range` | For `EPGT2`. The lowest and highest B1 the fit can use, also when it measures the fat T2. A B1 above 1 gives nearly the same signal as one below 1, so the default stops at 1. Use for example `[1.0, 1.6]` when the B1 of a protocol is really above 1. You can see this when the B1 map is low everywhere (about 0.7) and the water T2 is a few ms too long. `"Jcoupling"` only works between 0.3 and 1. Data that is already processed is not redone after a change. | `[0.3, 1.0]` |
| `EPGExchange` | For `EPGT2`. With `true` the fit includes that muscle water exchanges signal with the protons of proteins (magnetization transfer). The fit then follows the measured signal better. The water T2 changes little on average, but can change by up to 1 or 2 ms in single muscles, so use the same setting for a whole study. Data that is already processed is not redone after a change. | `false` |
| `EPGPulseRelaxation` | For `EPGT2`. With `true` the fit includes that the signal also decays while the radiofrequency pulses are on. Without it the pulses are treated as infinitely short, which gives a too long water T2 where the B1 is low. It needs the pulse shapes of the protocol (`Settings`), not fixed flip angles, and only works on the water and the single peak fat. Use the same setting for a whole study. Data that is already processed is not redone after a change. | `false` |

### Merging options

| Key | What it is for | Default / allowed values |
| --- | --- | --- |
| `Padding` | Pads the overlap region with this many slices. Has no effect when `Overlap` is `0`. | `0` |
| `Motion` | Set to `false` to skip the motion correction between the chunks, and the alignment of the chunks when the `Target` is a map of the same dataset. | `true` |
| `Reverse` | Use when the chunks were acquired in the reverse order, so that they are stacked from the other end. Only used for data without a scanner position (converted before QMRITools 5.6); otherwise the order comes from the position. | `false` |
| `SplitRegistration` | Registers the chunks separately for the left and right side, except the top chunks. When the data has a scanner position, top means the head end, also for feet-first scans. `true` keeps the top chunk whole, a number `n` keeps the top `n` chunks whole (for example `2` when the pelvis is in the second chunk), `false` keeps all chunks whole. Any other value gives a warning in the log and counts as `true`. | `true` (= `1`) |

### Segment options

| Key | What it is for | Default / allowed values |
| --- | --- | --- |
| `Location` (other values) | Region-specific sets of the older models. Names ending in `Body` (`"LegsBody"`, `"LegsHipBody"`, `"HipBody"`, `"UpperLegsBody"`, `"LowerLegsBody"`, `"ShoulderBody"`) are parts of the full-body model. The older sets are `"Legs"`, `"LegsHip"`, `"UpperLegs"`, `"LowerLegs"`, `"Hip"`, `"Shoulder"` and `"Arm"`. The `Labels` to use in the analysis are in [Segmentation](#segmentation). | `"Body"` |
| `Dimensions` | `"2D"` segments each slice on its own. `"3D"` uses the whole volume at once. Any other value gives a warning in the log and is read as `"3D"`. | `"3D"` |
| `Device` | Where the neural network runs. Use `"GPU"` only when your computer has a suitable graphics card. | `"CPU"` |
| `Method` | How the segmentation is made: `"Automatic"` (the QMRITools networks, saved as `seg_auto_…`), `"MuscleMap"` (saved as `seg_musclemap_…`) or `"Registration"` (saved as `seg_reg_…`). Give a list, for example `["Automatic", "MuscleMap"]`, to make several. `"Registration"` aligns an existing segmentation to your data instead of using a network. It uses the keys `Target`, `Moving`, `Segmentation` and `VoxSize` (voxel size to resample to). | `"Automatic"` |
| `MirrorInference` | The network also segments the left-right mirrored data, and the two results are averaged. This gives a better segmentation but doubles the time the network needs. Set to `false` to switch it off. Only used by the method `"Automatic"`. Existing segmentations are not redone by themselves after changing it. | `true` |
| `MuscleMapEnvironment` | The folder of the MuscleMap conda environment (the folder with `python.exe`). Only needed when it is not found in the usual conda places. | found automatically |

### Tractography options

| Key | What it is for | Default / allowed values |
| --- | --- | --- |
| `TractLength` | Shortest and longest tract, in mm. Shorter tracts are removed, longer tracts are cut. | `[15, 500]` |
| `TractAngle` | Largest angle change allowed per step of a tract, in degrees. | `25` |
| `TractSeed` | How many starting points (seeds) are used. A value below 1 is a fraction of the possible starting points. A value of 1 or more is the number of seeds. | `0.66` |
| `TractStep` | Length of each tracking step in mm. Any text, such as `"Automatic"`, lets the code choose. A number sets the step length. | `"Automatic"` |
| `TractMethod` | How each tracking step is calculated. The higher methods are more accurate on curved tracts and slower. | `"RK4"`; `"Euler"`, `"RK2"`, `"Heun"`, `"RK3"`, `"Heun3"` or `"RK4"` |
| `TractInterpolation` | How the tensor is read between voxels during tracking. `0` uses the nearest voxel, `1` interpolates linearly (smoother tracts, slower). | `0`; `0` or `1` |
| `SegmentLength` | Shortest and longest tract (mm) that is kept when the tracts are split per muscle. | `[15, 500]` |
| `BoneLabel` | Highest muscle label of the segmentation, written the same way as the analysis `Segmentation.Labels`: a number, a word, or both (the numbers per word are in the table under [Segmentation](#segmentation)). Labels `1` up to this number are muscles; the next 33 labels are bones (only used to draw the 3D picture of the tracts). Use `"Legs"` with the older leg models (`"Legs"`, `"LegsHip"`, `"LowerLegs"`). | `"Body"` |
| `HarmonicDenoise` | Set to `true` to denoise the fibre directions inside each muscle before the tracts are made. FA and MD do not change. Needs `Segmentation`: without the segmentation file no tracts are made, and the log tells you so. The tracts then stop at the edge of the muscles, and `Stopping` is not used. The denoised tensor is saved as an extra file. | `false` |
| `FlipPermute` | Flips or swaps the axes of the tensor when the orientation of your scanner differs from the standard. Format `[[flipX, flipY, flipZ], [axis1, axis2, axis3]]`. It is a separate setting from `FlipPermute` in `Process`, which corrects the gradient directions before the tensor is fitted. | `[[1,1,1],["x","y","z"]]` |

### Analysis options

| Key | What it is for | Default / allowed values |
| --- | --- | --- |
| `Analysis.Class` | Sets the name part of the analysis result files: `"Stacks"` gives `stk`, anything else `chunk`. The input files are found by the `Class` of their own dataset, so this does not have to match. Set it here, under `Analysis`. | Default: `chunk`. |
| `Analysis.UseFilter` | Adds the `_F` columns. Only voxels whose value in a second map is inside the range are used for them. Example: `[[0.0, 0.2], ["megre", "dix", "fatfr"]]`. | Default `"None"`. Otherwise `[[min, max], [map]]`, in the units of that map. |
| `Segmentation.Labels`, second item | The path to your own label file, instead of `"Body"`, `"Legs"`, `"Shoulder"` or `"Arm"`. | An ITK-SNAP label description file: one line per label, starting with the label number and ending with the muscle name in quotes. Lines starting with `#` are ignored. A name ending in `Left` or `Right` (for example `"Vastus lateralis Left"`) sets the side; other names get the side `Both`. |
