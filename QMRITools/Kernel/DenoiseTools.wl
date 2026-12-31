(* ::Package:: *)

(* ::Title:: *)
(*QMRITools DenoiseTools*)


(* ::Subtitle:: *)
(*Written by: Martijn Froeling, PhD*)
(*m.froeling@gmail.com*)


(* ::Section:: *)
(*Begin Package*)


BeginPackage["QMRITools`DenoiseTools`", Join[{"Developer`"}, Complement[QMRITools`$Contexts, {"QMRITools`DenoiseTools`"}]]];


(* ::Section:: *)
(*Usage Notes*)


(* ::Subsection::Closed:: *)
(*Functions*)


DeNoise::usage = 
"DeNoise[data, sigma, filterSize] removes Rician noise with standard deviation \"sigma\" from the given dataset using a kernel with size \"filterSize\" a gaussian kernel.

Output is data denoised.

DeNoise[] is based on DOI: 10.1109/TMI.2008.920609."

PCADeNoise::usage = 
"PCADeNoise[data] removes Rician noise from the data with PCA.
PCADeNoise[data, mask] removes Rician noise from the data with PCA only withing the mask.
PCADeNoise[data, mask, sig] removes Rician noise from the data with PCA only withing the mask using sig as prior knowledge or fixed value.

Output is de {data denoise, sigma map} by default if PCAOutput is Full then fitted {data denoise , {sigma fit, average sigma}, {number components, number of fitted voxesl, number of max fits}, total fit -time per 500 ittt}.
If PCARicianCorrect is True the denoised data is corrected for the Rician noise bias using RicianBiasCorrect with the fitted sigma map.
Kernel voxels that are exactly zero (e.g. outside the image or already masked) are not used for the fit. If less than a quarter of the kernel contains data the voxel is not denoised and its sigma is the given sigma (0 if not given).

With Parallelize -> True each kernel gets only its part of the data: a slab of slices for Method \"Patch\", a random batch of voxels for Method \"Similarity\".

PCADeNoise[] is based on DOI: 10.1016/j.neuroimage.2016.08.016 and 10.1002/mrm.26059."

RicianBiasCorrect::usage =
"RicianBiasCorrect[data, sigma] corrects the Rician noise bias of magnitude data (the expected magnitude is larger than the noise free signal at low SNR).
The data can be {z, y, x} or {z, t, y, x}. The sigma is the standard deviation of the noise in the magnitude data (as given by PCADeNoise), and can be a single value or a map {z, y, x}.
Voxels with sigma 0 are not changed.

Output is the data corrected for the noise bias.

The option Method can be \"Exact\" (default, the mean and std of the Rice distribution are inverted, which also gives the Gaussian sigma) or \"Approximate\" (sqrt[data^2 - sigma^2], valid for SNR > 3).

RicianBiasCorrect[] is based on DOI: 10.1016/j.jmr.2005.09.018 and 10.1016/j.neuroimage.2018.07.066."

P2SDenoise::usage = 
"P2SDenoise[data] removes noise from the data using self-supervised linear regression, where each volume is predicted from all other volumes.
P2SDenoise[data, mask] does the same but only within the mask.

The regression is fitted on Iterations random row sketches of 10% of the voxels and the predictions are averaged.
The option Method sets the sketch and can be \"Leverage\" (default, leverage score sampling) or \"Count\" (count sketch).

P2SDenoise[] is based on DOI:10.48550/arXiv.2011.01355 (Patch2Self) and Patch2Self2 (CVPR 2024)."

DenoiseCSIdata::usage = 
"DenoiseCSIdata[spectra] performs PCA denoising of the complex values spectra, data has to be 3D or 2D and the spectral dimensions is last, {x,y,z,spectra} or {x,y,spectra}.
For 2D data a patch has too few voxels, therefore PCAKernel^2 voxels with similar spectra are used and Method is ignored.

DenoiseCSIdata[] is based on DOI: 10.1002/mrm.28654."

DenoiseDynamicSpectraData::usage = 
"DenoiseDynamicSpectraData[spectra] performs PCA denoising of the complex values spectra, The data is given as a list of dynamically acquired spectra {dynamic ,spectra}."


AnisoFilterTensor::usage = 
"AnisoFilterTensor[tens, data] Filter the tensor tens using an anisotropic diffusion filter (Perona-Malik). 
It uses the diffusion weighted data data to find edges that are not visible in the tensor.
Edge weights based on the diffusion data are averaged over all normalized diffusion direction.

AnisoFilterTensor[tens] Same but does not use the data for edge identification.

Output is the smoothed tensor.

AnisoFilterTensor[] is based on DOI: 10.1109/ISBI.2006.1624856."

WeightMapCalc::usage = 
"WeightMapCalc[data] calculates a weight map which is used in AnisoFilterTensor.

Output is a weight map of the data which is high in isotropic regions and low at edges."


AnisoFilterData::usage = 
"AnisoFilterData[data] Filter the diffusion tensor data using an anisotropic filter based on the structure tensor of the data. 

Output is the smoothed data.

AnisoFilterData[] is based on DOI: 10.1016/j.jbiomech.2021.110540 and 10.1016/j.mri.2009.10.001 and 10.1371/journal.pone.0126953."


HarmonicDenoiseTensor::usage =
"HarmonicDenoiseTensor[tens, mask, vox] uses the harmonic denoising method to denoise the tensor within the mask.
Values for which the tensor is not defined but are within the mask will be filled in.
HarmonicDenoiseTensor[tens, seg, vox] will do the same for each segmentation label in seg.
HarmonicDenoiseTensor[tens, seg, vox, labs] will do the same for each segmentation label in seg that is specified in labs.

The option MaxIterations is {harmonic, sources}, the number of steps for the harmonic field and for the sources and sinks.

HarmonicDenoiseTensor[] is based on DOI: 10.1016/j.media.2011.01.005."



(* ::Subsection::Closed:: *)
(*Options*)


DeNoiseKernel::usage = 
"DeNoiseKernel is and option for DeNoise. Values can be \"Disk\", \"Box\" or \"Gaussian\"."

DeNoiseMonitor::usage = 
"DeNoiseMonitor is and option for DeNoise. Monitor the denoising progress."

DeNoiseIterations::usage = 
"DeNoiseIterations is and option for DeNoise. Specifies the number of the denoising iterations."


PCAKernel::usage = 
"PCAKernel is an option of PCADeNoise. It sets the kernel size."

PCAOutput::usage = 
"PCAOutput is an option of PCADeNoise. If output is full the output is {datao, {output[[1]], sigmat}, {output[[2]], output[[3]], j}, timetot}.
Else the output is {datao, sigmat}."

PCATolerance::usage = 
"PCATolerance is an option of PCADeNoise and should be an integer >= 0. Default value is 0, which removes exactly the noise components that are found. Each increase of 1 keeps one more component, i.e. the method removes less noise."

PCAWeighting::usage = 
"PCAWeighting is an option of PCADeNoise and can be True of False. Default value is False. When True the weights of the per voxel result are calculated based on the number of non noise components. Weighting is not possible with Parallelize True, which is the default, in that case PCAWeighting is ignored."

PCAClipping::usage = 
"PCAClipping is an option of PCADeNoise and can be True of False. If True the output is clipped between 0.9 times the minimum and 1.1 times the maximum absolute value of the input data."

PCARicianCorrect::usage =
"PCARicianCorrect is an option of PCADeNoise and can be True of False. Default value is False. If True the denoised data is corrected for the Rician noise bias with RicianBiasCorrect, using the fitted sigma. Not used if PCAComplex is True."

PCANoiseSigma::usage =
"PCANoiseSigma is an option of DenoiseCSIdata and can be \"Corners\" or \"Automatic\"."

PCAComplex::usage = 
"PCAComplex is an option of PCADeNoise and can be True of False. If set true the input data is expected to be {real, imag}."


AnisoStepTime::usage =
"AnisoStepTime is an option for AnisoFilterTensor and defines the diffusion time, when small more step are needed."

AnisoFilterSteps::usage =
"AnisoFilterSteps is an option for AnisoFilterTensor and defines the amount of diffusin steps taken. Higher is more smoothing."

AnisoWeightType::usage =
"AnisoWeightType is an option for AnisoFilterTensor and WeightMapCalc and defines the weighting, eigher 1, the exponent of (-g/kappa) or 2, 1/(1+g/kappa)."

AnisoKappa::usage =
"AnisoKappa is an option for AnisoFilterTensor and WeightMapCalc and defines the weighting strength, all data is normalize to 100 before filetering."

AnisoIterations::usage = 
"AnisoIterations is an options for AnisoFilterData. It specifies the amount of denoising iterations."

AnisoKernel::usage = 
"AnisoKernel is an options for AnisoFilterData. It defines the kernel size."


RadialBasisKernel::usage =
"RadialBasisKernel is an option for HarmonicDenoiseTensor. It defines the kernel size of the radial basis functions in mm."

RangeFA::usage =
"RangeFA is an option for HarmonicDenoiseTensor. It defines the range of the FA values of voxels to include in the minimization."

RangeMD::usage =
"RangeMD is an option for HarmonicDenoiseTensor. It defines the range of the MD values of voxels to include in the minimization."



(* ::Subsection::Closed:: *)
(*Error Messages*)


DeNoise::data =
"Error: not able to process the combination of this data set (Dimensions `2` ) with the given size kernel `1`, possibilities:
- 2D data, 2D kernel, sigma = single value
- 3D data, 2D kernel, sigma = single value or list with value specified for each slice
- 3D data, 3D kernel, sigma = single value
- 4D data, 2D kernel, sigma = single value or 2D array with value specified for each slice and diffusion direction
- 4D data, 3D kernel, sigma = single value or list with value specified for each diffusion direction"

DeNoise::filt =
"Error: The dimension of the kernel (`1`D) is of higher order than the dimension of the dataset (`2`D)."

DeNoise::dim =
"Error: The dimension of the sigmap (`1`) is not the same as the dimension of the dataset (`2`)."

DeNoise::kern = 
"Error: Unknown kernel type:`1`, use \"Gaussian\", \"Box\" or \"Disk\"."

DeNoise::sig =
"Data and sigma are of unequal dimensions. Data: `1`, Sigma: `2`."

PCADeNoise::rician =
"Rician bias correction is not performed because the data is complex and has no Rician noise bias."


(* ::Section:: *)
(*Functions*)


Begin["`Private`"]


(* ::Subsection:: *)
(*Denoise*)


(* ::Subsubsection::Closed:: *)
(*Denoise*)


Options[DeNoise] = {DeNoiseKernel -> "Gaussian", DeNoiseMonitor -> False, DeNoiseIterations -> 1};

SyntaxInformation[DeNoise] = {"ArgumentsPattern" -> {_, _, _, OptionsPattern[]}};

DeNoise[dat_, sigi_, filt_, OptionsPattern[]] := Module[{kern, out, type, dimsig, dimdat, data, sig},
	sig = N@sigi;
	data = ToPackedArray@N@dat;
	(*Check dimensions,must be of lower order than data*)
	If[ArrayQ[sig] && (ArrayDepth[data] == 3 || ArrayDepth[data] == 4),
		dimsig = Dimensions[sig];
		dimdat = Dimensions[data];
		If[(ArrayDepth[data] == 3 && dimsig != dimdat) || ArrayDepth[data] == 4 && dimsig != dimdat[[{1, 3, 4}]],
			Return[Message[DeNoise::dim, dimsig, dimdat]]
		];
	];

	(*Check dimensions,filter must be of lower order than data*)
	If[Length[filt] > ArrayDepth[data], Return[Message[DeNoise::filt, Length[filt], ArrayDepth[data]]]];

	(*Create filter*)
	kern = Switch[type = OptionValue[DeNoiseKernel],
		"Box", kern = BoxMatrix[filt]/Total[Flatten[BoxMatrix[filt]]],
		"Disk", kern = DiskMatrix[filt]/Total[Flatten[DiskMatrix[filt]]],
		"Gaussian", kern = GaussianMatrix[{filt}],
		_, Return[Message[DeNoise::kern, type]];
	];
	If[OptionValue[DeNoiseMonitor], PrintTemporary["Using " <> type <> " kernel."]];

	out = ToPackedArray@N@Nest[DeNoisei[#, sig, filt, kern] &, data, OptionValue[DeNoiseIterations]];
	If[
		ArrayQ[out], Return[Clip[out, {0.9 Min[data], 1.1 Max[data]}]],
		Return[Message[DeNoise::data, Dimensions[sig], Dimensions[data]]]
	]
]


(* ::Subsubsection::Closed:: *)
(*DeNoisei*)


(*Applying 2D kernel on 2D dataset*)
DeNoisei[data_?MatrixQ,sig_,filt_,kern_?MatrixQ]:=DeNoiseApp[data,sig,filt,kern]

(*Applying 3D kernel on 3D dataset*)
DeNoisei[data:{_?MatrixQ..},sig_,filt_,kern:{_?MatrixQ..}]:=DeNoiseApp[data,sig,filt,kern]

(*Applying 2D kernel on 3D dataset, Using one sigma value for all slices*)
DeNoisei[data:{_?MatrixQ..},sig_,filt_,kern_?MatrixQ]:=If[NumberQ[sig],
	Map[DeNoiseApp[#,sig,filt,kern]&,data],
	MapThread[DeNoiseApp[#1,#2,filt,kern]&,{data,sig}]
]

(*Applying 2D kernel on 4D dataset, Using one sigma value for all slices and directions.*)
DeNoisei[data:{{_?MatrixQ..}..},sig_,filt_,kern_?MatrixQ]:=If[NumberQ[sig],
	Map[DeNoiseApp[#,sig,filt,kern]&,data,{2}],
	Transpose[Map[MapThread[DeNoiseApp[#1,#2,filt,kern]&,{#,sig}]&,Transpose[data]]]
]

(*Applying 3D kernel on 4D dataset, Using one sigma value for all diffusion directions*)
DeNoisei[data:{{_?MatrixQ..}..},sig_,filt_,kern:{_?MatrixQ..}]:=Transpose[Map[DeNoiseApp[#1,sig,filt,kern]&,Transpose[data]]]


(* ::Subsubsection::Closed:: *)
(*DeNoiseApp*)


DeNoiseApp[data_, sig_, filt_, kern_] := Module[{secMod, quadMod},
	secMod = ListConvolve[kern, data^2, Transpose[{filt + 1, -(filt + 1)}], 0.];
	quadMod = ListConvolve[kern, data^4, Transpose[{filt + 1, -(filt + 1)}], 0.];
	If[NumberQ[sig],
		NoiseAppCN[secMod, quadMod, data, sig],
		NoiseAppC[secMod, quadMod, data, sig]
	]
]

NoiseAppCN = Compile[{{secMod, _Real, 2}, {quadMod, _Real, 2}, {data, _Real, 2}, {sig, _Real, 0}},
	Block[{top, div, K, deb},
		top = (4 sig^2 (secMod - sig^2));
		div = (quadMod - secMod^2) + 10^-10;
		K = (1 - top/div);
		deb = Sqrt[Clip[(secMod - 2 sig^2) + (K (data^2 - secMod)), {0., Infinity}]]
	]];

NoiseAppC = Compile[{{secMod, _Real, 2}, {quadMod, _Real, 2}, {data, _Real, 2}, {sig, _Real, 2}},
	Block[{top, div, K, deb},
		top = (4 sig^2 (secMod - sig^2));
		div = (quadMod - secMod^2) + 10^-10;
		K = (1 - top/div);
		deb = Sqrt[Clip[(secMod - 2 sig^2) + (K (data^2 - secMod)), {0., Infinity}]]
	]];

NoiseAppCN = Compile[{{secMod, _Real, 3}, {quadMod, _Real, 3}, {data, _Real, 3}, {sig, _Real, 0}},
	Block[{top, div, K, deb},
		top = (4 sig^2 (secMod - sig^2));
		div = (quadMod - secMod^2) + 10^-10;
		K = (1 - top/div);
		deb = Sqrt[Clip[(secMod - 2 sig^2) + (K (data^2 - secMod)), {0., Infinity}]]
	]];

NoiseAppC = Compile[{{secMod, _Real, 3}, {quadMod, _Real, 3}, {data, _Real, 3}, {sig, _Real, 3}},
	Block[{top, div, K, deb},
		top = (4 sig^2 (secMod - sig^2));
		div = (quadMod - secMod^2) + 10^-10;
		K = (1 - top/div);
		deb = Sqrt[Clip[(secMod - 2 sig^2) + (K (data^2 - secMod)), {0., Infinity}]]
	]];


(* ::Subsection:: *)
(*PCADenoise*)


(* ::Subsubsection::Closed:: *)
(*PCADeNoise*)


Options[PCADeNoise] = {
	PCAKernel -> 5, 
	PCAOutput -> False,
	PCATolerance -> 0, 
	PCAWeighting -> False, 
	PCAClipping -> True,
	PCAComplex->False,
	PCARicianCorrect -> False,
	Method -> "Similarity",
	MonitorCalc -> False,
	Parallelize -> True
};

SyntaxInformation[PCADeNoise] = {"ArgumentsPattern" -> {_, _., _., OptionsPattern[]}};

PCADeNoise[data_, opts : OptionsPattern[]] := PCADeNoise[data, 1, 0., opts];

PCADeNoise[data_, mask_, opts : OptionsPattern[]] := PCADeNoise[data, mask, 0., opts];

PCADeNoise[datai_, maski_, sigmai_, OptionsPattern[]] := Block[{
		weight, ker, tol, mon, data, min, max, maskd, mask, sigma, zdim, ydim, xdim, dDim, 
		k, m, off, datao, weights, sigmat, sigmati, nmati, clip, comp, len,
		output, j, sigi, zm, ym, xm, zp, yp, xp, fitdata, sigo, Nes, datn, 
		weightFun, posV, length, nearPos, nb, bat, loc, p, pi, pos, np, met, comps,
		mid, pad, fun, par, dimv, coors, bias, x, y, z, mf, sel, ns, sz, cnt, slabs, zMin, zMax, zs, ze
	},

	(*tollerane if>0 more noise components are kept*)
	{met, mon, weight, tol, ker, clip, comp, par, bias} = OptionValue[{Method, MonitorCalc, PCAWeighting,
		PCATolerance, PCAKernel, PCAClipping, PCAComplex, Parallelize, PCARicianCorrect}];
	If[par, weight = False];
	If[bias && comp, Message[PCADeNoise::rician]];

	(*concatenate complex data and make everything numerical to speed up*)
	comps = False;
	data = ToPackedArray@N@If[comp, 
		clip = False;
		data = If[Length@datai===2, datai, comps = True; Through[{Re, Im}[datai]]];
		Join[data[[1]], data[[2]], 2],
		datai
	];

	(*prep data and masks*)
	{min, max} = {0.9, 1.1} MinMax[Abs[data]];
	maskd = Unitize@Total@Transpose[data];
	mask = ToPackedArray[N@(maski maskd)];
	sigma = ToPackedArray[N@sigmai];

	(*get data dimensions*)
	{zdim, dDim, ydim, xdim} = Dimensions[data];
	ker = If[EvenQ[ker] && met =!= "Similarity", ker - 1, ker];
	k = Round[ker^3];
	m = Min[dDim, k];
	mid = Ceiling[ker^3/2];

	(*define sigma*)
	sigma = If[NumberQ[sigma], ConstantArray[sigma, {zdim, ydim, xdim}], sigma];

	(*define weighting function*)
	weightFun = If[weight, 1./(m - #)&, 1.&];

	(*pad the data with kernel offset*)
	off = Round[(ker - 1)/2];
	pad = (off + 1){{1, 1}, {1, 1}, {1, 1}};
	data = ArrayPad[data, Insert[pad, {0, 0}, 2], 0.];
	mask = ArrayPad[mask, pad, 0.];
	sigma = ArrayPad[sigma, pad, 0.];

	Switch[met,

		(*--------------use similar signals--------------*)
		"Similarity",
		(*select similar voxels on a masked smoothed copy, selection on the noisy data correlates the noise and biases sigma low*)
		(*box ListConvolve, the builtin MeanFilter is about 15x slower on 3D arrays*)
		mf = ListConvolve[ConstantArray[1., {3, 3, 3}], mask, {2, 2, 2}, 0.];
		sel = First@DataToVector[Transpose[DivideNoZero[ListConvolve[ConstantArray[1., {3, 3, 3}], mask #, {2, 2, 2}, 0.], mf] & /@ Transpose[data]], mask];

		(*vectorize data*)
		{data, posV} = DataToVector[data, mask];
		sigma = First@DataToVector[sigma, mask];

		(*parameters for monitor*)
		length = Length[data];
		pos = Range@length;

		(*get positions of similar signals but in random batches such that nearest has speed*)
		np = 50000;
		BlockRandom[
			SeedRandom[1234];
			pos = If[length <= np, {pos},
				np = Ceiling[length/Ceiling[length/np]];
				Partition[RandomSample[pos], np, np, {1, 1}, {}]
			];

			(*for each random batch find the nearest voxels, packed per batch*)
			If[mon, PrintTemporary["Preparing data similarity"]];
			nb = ToPackedArray@Nearest[sel[[#]] -> #, sel[[#]], 2 k,
				DistanceFunction -> EuclideanDistance, Method -> "Scan",
				WorkingPrecision -> MachinePrecision] & /@ pos;
			sel = {};

			(*per voxel itself and k - 1 random neighbours, filled in voxel order into one packed array*)
			bat = loc = ConstantArray[0, length];
			Do[
				bat[[pos[[b]]]] = b;
				loc[[pos[[b]]]] = Range[Length[pos[[b]]]]
			, {b, Length[pos]}];
			nearPos = ConstantArray[0, {length, k}];
			Do[nearPos[[i]] = Prepend[RandomSample[Rest@nb[[bat[[i]], loc[[i]]]], k - 1], i], {i, length}];
			nb = bat = loc = {};
		];

		(*perform denoising*)
		j = 0;
		If[mon, PrintTemporary["Performing the denoising"]];
		If[mon&&!par, PrintTemporary[ProgressIndicator[Dynamic[j], {0, length}]]];

		If[weight,
			(*--------------use weighting---------------*)

			(*output data*)
			datao = 0. data;
			weights = sigmat = sigmati = nmati = datao[[All, 1]];

			Map[(
				If[!par,j++];
				p = #;
				pi = First@p;

				(*perform the fit and reconstruct the noise free data*)
				{sigo, Nes, datn} = PCADeNoiseRows[data[[p]], sigma[[pi]], tol];
				weight = weightFun[Nes];

				(*sum data and sigma and weight for number of components*)
				datao[[p]] += weight datn;
				sigmat[[p]] += weight sigo;
				weights[[p]] += weight;

				(*output sig, Nest and iterations*)
				sigmati[[pi]] = sigo;
				nmati[[pi]] = Nes;
			) &, nearPos];

			(*make everything in arrays*)
			datao = VectorToData[DivideNoZero[datao, weights], posV];
			sigmat = VectorToData[DivideNoZero[sigmat, weights], posV];
			output = {VectorToData[sigmati, posV], VectorToData[nmati, posV]};
			
			,
			
			(*--------------no weighting allows parallel ---------------*)

			(*jobs per batch, the similar voxels are in the same batch so each job gets only the rows of its batch*)
			If[par && $KernelCount === 0, LaunchKernels[]];
			ns = If[par, Ceiling[2 $KernelCount/Length[pos]], 1];
			pos = Sort /@ pos;
			cnt = ConstantArray[0, length];
			Do[cnt[[p]] = Range[Length[p]], {p, pos}];
			slabs = Flatten[Table[
				sz = Ceiling[Length[p]/ns];
				{data[[p]], sigma[[p]], #} & /@ Partition[ArrayReshape[cnt[[Flatten[nearPos[[p]]]]], {Length[p], k}], sz, sz, {1, 1}, {}]
			, {p, pos}], 1];
			(*the jobs hold all data that is needed*)
			data = sigma = nearPos = {};

			(*denoise one job, returns packed {center rows, sigma, number of components}*)
			fun = With[{tol = tol, par = par}, Function[{dat, sig, rows}, Block[{so, ne, dn},
				ToPackedArray /@ Transpose@Map[(
					If[!par, j++];
					{so, ne, dn} = PCADeNoiseRows[dat[[#]], sig[[First@#]], tol];
					{First@dn, so, ne}
				) &, rows]
			]]];

			output = If[par,
				DistributeDefinitions[PCADeNoiseRows];
				ParallelMap[Apply[fun], slabs, Method -> "FinestGrained"],
				fun @@@ slabs
			];
			slabs = {};

			(*back to the voxel order*)
			cnt = Ordering[Flatten[pos]];
			{datao, sigmat, nmati} = (Join @@ #)[[cnt]] & /@ Transpose[output];

			(*make everything in arrays*)
			datao = VectorToData[datao, posV];
			sigmat = VectorToData[sigmat, posV];
			output = {sigmat, VectorToData[nmati, posV]};
		];

		,
		(*--------------use patch---------------*)

		_,
		(*voxel coordinates from the mask only, DataToVector would also copy the whole data*)
		dimv = Dimensions[mask];
		coors = SparseArray[Round@mask]["ExplicitPositions"];

		(*define runtime parameters and data*)
		pad = off + 1;
		data[[;;pad]] = Reverse[data[[-2 pad;;-pad-1]]];
		data[[-pad;;]] = Reverse[data[[pad+1;;2 pad]]];
		data = RotateDimensionsLeft[Transpose[data]];

		(*parameters for monitor*)
		j = 0;
		length = Length@coors;
		If[mon&&!par, PrintTemporary[ProgressIndicator[Dynamic[j], {0, length}]]];

		If[weight,

			(*ouput data*)
			datao = 0. data;
			weights = sigmat = datao[[All, All, All, 1]];

			(*perform denoising*)
			output = Transpose@Map[(j++;
					{z, y, x} = #;
					
					(*define initial sigma and get pixel range and data*)
					{{zm, ym, xm}, {zp, yp, xp}} = {{z, y, x} - off, {z, y, x} + off};
					fitdata = ArrayReshape[data[[zm ;; zp, ym ;; yp, xm ;; xp]], {k, dDim}];
					sigi = sigma[[z, y, x]];

					(*perform the fit and reconstruct the noise free data*)
					{sigo, Nes, datn} = PCADeNoiseRows[fitdata, sigi, tol];

					(*reshape the vector into kernel box and get the weightes*)
					datn = Fold[Partition, datn, {ker, ker}];
					weight = weightFun[Nes];

					(*sum data and sigma and weight for numer of components*)
					datao[[zm ;; zp, ym ;; yp, xm ;; xp, All]] += (weight datn);
					sigmat[[zm ;; zp, ym ;; yp, xm ;; xp]] += weight sigo;
					weights[[zm ;; zp, ym ;; yp, xm ;; xp]] += weight;

					(*output sig, Nest and iterations*)
					{sigo, Nes}
				)&, coors];

			(*correct output data for weightings*)
			datao = Transpose@RotateDimensionsRight[Re@DivideNoZero[datao, weights]];
			sigmat = DivideNoZero[sigmat, weights];
			output = VectorToData[#, {dimv, coors}] & /@ output;

			,

			(*z-slabs, each kernel gets only its slab plus the kernel margin, never the whole data*)
			If[par && $KernelCount === 0, LaunchKernels[]];
			ns = If[par, 2 $KernelCount, 1];
			{zMin, zMax} = MinMax[coors[[All, 1]]];
			sz = Ceiling[(zMax - zMin + 1)/ns];
			(*coors are sorted on z, so each slab is a contiguous range of coors*)
			cnt = Accumulate@Prepend[BinCounts[Quotient[coors[[All, 1]] - zMin, sz] + 1, {1, ns + 1, 1}], 0];
			slabs = Table[If[cnt[[i]] === cnt[[i + 1]], Nothing,
				zs = zMin + (i - 1) sz;
				ze = Min[zMax, zs + sz - 1];
				{data[[zs - off ;; ze + off]], sigma[[zs - off ;; ze + off]],
					Transpose[Transpose[coors[[cnt[[i]] + 1 ;; cnt[[i + 1]]]]] - {zs - off - 1, 0, 0}]}
			], {i, ns}];
			(*the slabs hold all data that is needed*)
			data = sigma = {};

			(*denoise one slab, returns packed {center rows, sigma, number of components}*)
			fun = With[{k = k, dDim = dDim, mid = mid, off = off, tol = tol, par = par}, Function[{dat, sig, crs}, Block[{zi, yi, xi, so, ne, dn},
				ToPackedArray /@ Transpose@Map[(
					If[!par, j++];
					{zi, yi, xi} = #;
					{so, ne, dn} = PCADeNoiseRows[ArrayReshape[dat[[zi - off ;; zi + off, yi - off ;; yi + off, xi - off ;; xi + off]], {k, dDim}], sig[[zi, yi, xi]], tol];
					{dn[[mid]], so, ne}
				) &, crs]
			]]];

			output = If[par,
				DistributeDefinitions[PCADeNoiseRows];
				ParallelMap[Apply[fun], slabs, Method -> "FinestGrained"],
				fun @@@ slabs
			];
			slabs = {};
			{datao, sigmat, nmati} = Join @@@ Transpose[output];

			datao = VectorToData[datao, {dimv, coors}];
			sigmat = VectorToData[sigmat, {dimv, coors}];
			output = {sigmat, VectorToData[nmati, {dimv, coors}]};
		];
	];

	pad = off + 2;
	datao = datao[[pad;;-pad, All, pad;;-pad, pad;;-pad]];
	sigmat = sigmat[[pad;;-pad, pad;;-pad, pad;;-pad]];
	output = output[[All, pad;;-pad, pad;;-pad, pad;;-pad]];
	
	(*correct the Rician noise bias*)
	If[bias && !comp, datao = RicianBiasCorrect[datao, sigmat]];

	(*define output, split it if data is complex*)
	datao = Which[
		comp, len = Round[Length[datao[[1]]]/2]; {datao[[All,1;;len]], datao[[All,len+1;;-1]]},
		clip, Clip[datao, {min, max}], 
		True, datao
	];

	If[comps, datao = datao[[1]]+ I datao[[2]]];

	If[OptionValue[PCAOutput],
		(*fitted dta,average sigma,{sigma fit,number components, number of fitted voxesl,number of max fits}*)
		{datao, sigmat, output},
		{datao, sigmat}
	]
]


(* ::Subsubsection::Closed:: *)
(*PCADeNoiseRows*)


(*internal function*)
PCADeNoiseRows[data_, sigi_?NumberQ, toli_] := Block[{
		keep, nk, k, dd, sig, tol, out, outk
	},

	(*rows without data carry no noise, only these are used for the fit*)
	{k, dd} = Dimensions[data];
	keep = Flatten@Position[Unitize@Total[Abs[data], {2}], 1];
	nk = Length[keep];

	Which[
		(*all rows have data*)
		nk === k,
		PCADeNoiseFit[data, sigi, PCADeNoiseDims[k, dd], toli],

		(*too few rows with data to denoise, give the data back*)
		nk < k/4,
		{sigi, 0, data},

		(*fit the rows with data and fill the others with zeros*)
		True,
		{sig, tol, outk} = PCADeNoiseFit[data[[keep]], sigi, PCADeNoiseDims[nk, dd], toli];
		out = 0. data;
		out[[keep]] = outk;
		(*the number of removed components is relative to the full size*)
		{sig, tol + Min[k, dd] - Min[nk, dd], out}
	]
]

PCADeNoiseDims[k_, dd_] := If[dd < k, {False, dd, k}, {True, k, dd}]


(* ::Subsubsection::Closed:: *)
(*PCADeNoiseFit*)


(*internal function*)
PCADeNoiseFit[data_, sigi_?NumberQ, {trans_, m_, n_}, toli_] := Block[{
		xmat, xmatT, val, mat, pi, sig, tol, out
	},

	(*perform decomp*)
	{xmat, xmatT} = If[trans, {data, Transpose@data}, {Transpose@data, data}];
	{val, mat} = Reverse /@ Eigensystem[xmat . xmatT];

	(*if sigma is given perform with fixed sigma,else fit both*)
	{pi, sig} = GridSearch[Re[val], m, n, sigi];

	(*number of noise components that are removed, pi minus tol*)
	tol = Round[Clip[pi - toli, {0, m - 1}]];

	(*give output,simga,number of removed noise comp,and denoised matrix*)
	out = Transpose[mat[[tol + 1 ;;]]] . (mat[[tol + 1 ;;]] . xmat);
	out = If[trans, out, Transpose@out];
	
	{sig, tol, out}
]


GridSearch = Compile[{{val, _Real, 1}, {m, _Integer, 0}, {n, _Integer, 0}, {sig, _Real, 0}}, Block[
	{valn, sigq1, sigq2, p, pi, si},

	(*calculate all possible values for eq1 and eq2*)
	valn = val[[;; -2]] / n;
	p = Range[m - 1];
	sigq1 = Accumulate[valn] / p;
	sigq2 = (valn - First[valn]) / (4 Sqrt[N[p/(n - (m - (p + 1)))]]);

	(*find at which value eq1>eq2*)
	pi = Max[1, Total[1 - UnitStep[If[sig === 0.,
		sigq2 - sigq1,
		Mean[{sigq1, sigq2}] - sig^2
	]]]];
	si = Sqrt[Max[0, sigq1[[pi]]]];

	(*give output*)
	{pi, si}
], RuntimeOptions -> {"Speed", "WarningMessages" -> False}, Parallelization -> True];


(* ::Subsubsection::Closed:: *)
(*RicianBiasCorrect*)


Options[RicianBiasCorrect] = {Method -> "Exact"};

SyntaxInformation[RicianBiasCorrect] = {"ArgumentsPattern" -> {_, _, OptionsPattern[]}};

RicianBiasCorrect[data_, sigma_, OptionsPattern[]] := Block[{dataN, sigmaN, exact, table, floorRatio, tableStep},

	(*make data and sigma numerical*)
	dataN = ToPackedArray@N@data;
	sigmaN = ToPackedArray@N@sigma;

	(*broadcast the sigma map over the fourth dimension*)
	sigmaN = If[ArrayDepth[sigmaN] === 3 && ArrayDepth[dataN] === 4,
		Transpose[ConstantArray[sigmaN, Dimensions[dataN][[2]]], {2, 1, 3, 4}],
		sigmaN
	];

	(*grid to invert the mean and std of the Rice distribution*)
	{table, floorRatio, tableStep} = CalcRiceGrid[];

	(*correct each value*)
	exact = Boole[OptionValue[Method] === "Exact"];
	ToPackedArray@N@RicianBiasC[dataN, sigmaN, exact, table, floorRatio, tableStep]
]


(*internal function*)
CalcRiceGrid[] := Block[{theta, theta2, varRatio, meanOverStd, signalOverStd, floorRatio, tableStep, table},

	(*grid of the Rice parameter, theta is the snr of the gaussian noise*)
	theta = Range[0., 25., 25./1000];
	theta2 = theta^2;
	varRatio = 2. + theta2 - (Pi/8.) Exp[-theta2/2.] ((2. + theta2) BesselI[0, theta2/4.] + theta2 BesselI[1, theta2/4.])^2;

	(*mean over std of the magnitude and the signal over std for each theta*)
	meanOverStd = Sqrt[(2. + theta2)/varRatio - 1.];
	signalOverStd = theta/Sqrt[varRatio];

	(*lowest mean over std, this is the Rayleigh distribution of pure noise*)
	floorRatio = Sqrt[2./(2. - Pi/2.) - 1.];

	(*table of the signal over std, uniform in the fourth root of the distance to the Rayleigh value, covers mean over std up to 20*)
	tableStep = 2.1/1024;
	table = Interpolation[Transpose[{Abs[meanOverStd - floorRatio]^0.25, signalOverStd}]][tableStep Range[0, 1024]];

	{ToPackedArray@N@table, floorRatio, tableStep}
]


RicianBiasC = Compile[{{mag, _Real, 0}, {sigma, _Real, 0}, {exact, _Integer, 0}, {table, _Real, 1}, {floorRatio, _Real, 0}, {tableStep, _Real, 0}}, Block[
	{ratio, pos, index, frac},

	ratio = mag / Max[sigma, 10.^-12];
	Which[
		(*no noise, nothing to correct*)
		sigma <= 0., mag,
		(*approximate, also exact for high snr*)
		exact === 0 || ratio > 20., Sqrt[Max[0., mag^2 - sigma^2]],
		(*below the noise floor, mean over std of a Rayleigh distribution*)
		ratio <= floorRatio, 0.,
		(*interpolate the table with the inverted mean and std of the Rice distribution*)
		True,
		pos = (ratio - floorRatio)^0.25 / tableStep;
		index = Min[Floor[pos], Length[table] - 2];
		frac = pos - index;
		sigma ((1. - frac) table[[index + 1]] + frac table[[index + 2]])
	]
], RuntimeAttributes -> {Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}];


(* ::Subsubsection::Closed:: *)
(*P2SDenoise*)


Options[P2SDenoise] = {
	Threshold -> 2, 
	Iterations -> 10, 
	Method -> "Leverage"
};

SyntaxInformation[	P2SDenoise] = {"ArgumentsPattern" -> {_, _., _., OptionsPattern[]}};

P2SDenoise[data_, opts : OptionsPattern[]] := P2SDenoise[data, 1, opts];

P2SDenoise[data_, mask_, opts : OptionsPattern[]] := Block[{
		back, dat, coor, msk, ran, n, d, di, matS
	},
	(*make selection mask and vectorize data*)
	back = Round[mask Mask[NormalizeMeanData[data], OptionValue[Threshold]]];
	{dat, coor} = DataToVector[data, back];
	dat = ToPackedArray@N@dat;
	msk = N@Unitize[dat];
	ran = {0., 1.1 Max[dat]};

	(*sketch the voxel rows down to 10%, one sketch per iteration*)
	{n, d} = Dimensions@dat;
	di = Range[d];
	matS = If[OptionValue[Method] === "Count", CountSketch, LeverageSketch][dat, Round[0.1 n], OptionValue[Iterations]];

	(*predict each volume from all others per sketch and average the predictions*)
	ToPackedArray@N@Clip[VectorToData[msk Transpose[Table[Mean[(
		dat[[All, Complement[di, {i}]]] . LeastSquares[#[[All, Complement[di, {i}]]], #[[All, i]]]
	) & /@ matS], {i, d}]], coor], ran]
]


(* ::Subsubsection::Closed:: *)
(*CountSketch*)


CountSketch[mat_?MatrixQ, s_Integer] := CountSketch[mat, s, 1]

CountSketch[mat_?MatrixQ, s_Integer, ns_Integer] := Block[{n, d, S},
	{n, d} = Dimensions@mat;
	SeedRandom[1234];
	Table[
		(*hash each row to one of s output rows with a random sign*)
		S = SparseArray[Thread[{RandomInteger[{1, s}, n], Range[n]}] -> RandomChoice[{-1, 1}, n], {s, n}];
		S . mat
	, {ns}]
]


(* ::Subsubsection::Closed:: *)
(*LeverageSketch*)


LeverageSketch[mat_?MatrixQ, s_Integer] := LeverageSketch[mat, s, 1]

LeverageSketch[mat_?MatrixQ, s_Integer, ns_Integer] := Block[{
		n, d, S, probs, index
	},
	{n, d} = Dimensions@mat;

	(*Leverage scores which are squared row norms of U*)
	probs = Total[SingularValueDecomposition[mat, d][[1]]^2, {2}];
	probs = probs / Total[probs];

	(*Sampling and rescaling matrix based on probabilities*)
	SeedRandom[1234];
	Table[
		index = RandomSample[probs -> Range[n], s];
		S = SparseArray[Thread[{Range[s], index}] -> 1 / Sqrt[s probs[[index]]], {s, n}];
		S . mat
	, {ns}]
]


(* ::Subsubsection::Closed:: *)
(*DenoiseCSIdata*)


Options[DenoiseCSIdata] = {PCAKernel -> 5, PCANoiseSigma->"Corners", PCAWeighting ->True, Method->"Patch"}

SyntaxInformation[DenoiseCSIdata]={"ArgumentsPattern"->{_, OptionsPattern[]}}

DenoiseCSIdata[spectra_, opts:OptionsPattern[]] := First@DenoiseCSIdata[{spectra}, opts] /; ArrayDepth[spectra] === 3

DenoiseCSIdata[spectra_, OptionsPattern[]] := Block[{sig, len, spectraDen, nn ,sel, ker, met},
	(* assusmes data is (x,y,z,spectra)*)
	len = Dimensions[spectra][[-1]];

	(*get the corner voxels to calcluate the noise standard deviation or automatic estimation*)

	sig = Switch[OptionValue[PCANoiseSigma],
		"Corners2",
		0.9 StandardDeviation[Flatten[spectra[[{1, -1}, {1, -1}, {1, -1}]]]],
		"Corners", 
		nn = Flatten[spectra[[{1, -1}, {1, -1}, {1, -1}]]];
		sel = FindOutliers[Re@nn, OutlierRange -> 5] FindOutliers[Im@nn, OutlierRange -> 5];
		nn = Pick[nn, sel, 1];
		StandardDeviation[nn]/Sqrt[2]
		,
		"Automatic", 0
	];

	(*a single slice has no neighbours for a patch, use the same number of similar voxels*)
	{ker, met} = OptionValue[{PCAKernel, Method}];
	If[Length[spectra] === 1,
		ker = N@Min[ker^2, Floor[Times @@ Dimensions[spectra][[;; 3]]/2]]^(1/3);
		met = "Similarity"
	];

	(*Denoise the spectra data*)
	{spectraDen, sig} = PCADeNoise[Transpose[Join[Re@#, Im@#]]&[RotateDimensionsRight[spectra]], 1, sig, 
		PCAClipping -> False, MonitorCalc->False, Parallelize -> True, 
		PCAKernel -> ker, PCAWeighting ->OptionValue[PCAWeighting], Method->met
	];

	ToPackedArray@N@RotateDimensionsLeft[Transpose[spectraDen][[1 ;; len]] + Transpose[spectraDen][[len + 1 ;;]] I]
]


(* ::Subsubsection::Closed:: *)
(*DenoiseDynamicSpectraData*)


SyntaxInformation[DenoiseDynamicSpectraData]={"ArgumentsPattern"->{_}}

DenoiseDynamicSpectraData[spectra_] := Block[{len, data, sig, comp, trans, m, n},
	(*merge Re and Im data*)
	len = Dimensions[spectra][[-1]];
	data = Join[Re@#, Im@#] &[Transpose[spectra]];

	{m, n} = Dimensions[data];
	{trans, m, n} = If[m < n, {True, m, n}, {False, n, m}];

	(*perform denoising*)	
	{sig, comp, data} = PCADeNoiseFit[data, 0., {trans, m, n}, 0];

	(*reconstruct complex spectra*)
	data = Transpose[data[[;;len]] + I data[[len+1;;]]];

	(*output data and sigma*)
	{ToPackedArray@N@data, sig}
]


(* ::Subsection:: *)
(*AnisotropicFilterTensor*)


(* ::Subsubsection::Closed:: *)
(*AnisotropicFilterTensor*)


Options[AnisoFilterTensor] = {AnisoWeightType->2, AnisoKappa->5., AnisoStepTime->1, AnisoFilterSteps->5};

SyntaxInformation[AnisoFilterTensor] = {"ArgumentsPattern" -> {_, _, OptionsPattern[]}};

AnisoFilterTensor[tensi_,opts:OptionsPattern[]]:=AnisoFilterTensor[tensi, 1, opts]

AnisoFilterTensor[tensi_,dat_,OptionsPattern[]]:=Block[{
	weights,mn,j,datf,kers,wts,lambda,finDiff,wtsI,
	itt,time,kappa,type, tens
	},
	(*get the options*)
	itt=OptionValue[AnisoFilterSteps];
	time=OptionValue[AnisoStepTime];
	kappa=N@OptionValue[AnisoKappa];
	type=Clip[Round@OptionValue[AnisoWeightType],{1,2}];

	(*calculate the edges based on the diffusion images*)
	weights = If[dat===1,
		1,
		PrintTemporary["Determaning the weights based on the data."];
		WeightMapCalc[ToPackedArray@N@dat, AnisoKappa->kappa, AnisoWeightType->type]
	];

	(*get the fixed parameters*)
	tens = ToPackedArray@N@tensi;
	mn = Mean[tens[[1;;3]]];
	{kers, wts} = KernelWeights[];
	lambda = 1/Length[kers];

	(*filter the tensor*)
	PrintTemporary["Anisotropic filtering of the tensor."];
	j=0;PrintTemporary[ProgressIndicator[Dynamic[j],{0,itt 6}]];
	Table[
		(*Normalize the diffusion tensor*)
		datf = 100 DivideNoZero[tens[[tt]],mn];
		(*perform the diffusion smoothing iterations*)
		Do[
			j++;
			finDiff = FinDiffCalc[datf,kers];
			wtsI = weights WeightCalc[finDiff,wts,kappa,type];
			datf = datf+time lambda Total@(wtsI finDiff);
			,itt
		];
		(*revert tensor normalization*)
		datf=mn datf/100
		(*loop over tensor*)
	,{tt,1,6}]
]


(* ::Subsubsection::Closed:: *)
(*WeightMapCalc*)


Options[WeightMapCalc]={AnisoWeightType->2, AnisoKappa->10.};

SyntaxInformation[WeightMapCalc] = {"ArgumentsPattern" -> {_, OptionsPattern[]}};

WeightMapCalc[data_,OptionsPattern[]]:=Block[{
	kers,wts,weights,dat,dim,len, kappa, type, i
	},
	(*get the options*)
	kappa=N@OptionValue[AnisoKappa];
	type=Clip[Round@OptionValue[AnisoWeightType],{1,2}];

	(*get the kernerl and weights*)
	{kers,wts}=KernelWeights[];

	(*prepare output *)
	dim=Dimensions[data];
	len=dim[[2]];dim=Drop[dim,{2}];
	weights=ConstantArray[0,Prepend[dim,Length[wts]]];

	(*get the weighting for all diffusion images*)
	i=0;PrintTemporary[ProgressIndicator[Dynamic[i],{0,len}]];
	(
		i++;
		(*normalize the data*)
		dat=100 #/Max[Abs[#]];
		(*add to the weights*)
		weights+=WeightCalc[FinDiffCalc[dat,kers],wts,kappa,type];
	)&/@Transpose[ToPackedArray@N@data];

	(*normalize the weights between 0 and 1*)
	(*weights=Mean[weights];
	weights=weights/Max[weights];*)
	(#/Max[#])&/@weights
]


(* ::Subsubsection::Closed:: *)
(*KernelWeights*)


KernelWeights[]:=Block[{cent, ker, keri, wtsi},
	ker = ConstantArray[0, {3, 3, 3}];
	ker[[2, 2, 2]] = -1;
	cent = {2, 2, 2};
	Transpose[Flatten[Table[
		If[{i, j, k}==cent,
			Nothing,
			keri = ker; keri[[i, j, k]] = 1;
			wtsi = N@Norm[cent - {i, j, k}];
			{keri, 1/wtsi^2}
		]
	, {i, 1, 3}, {j, 1, 3}, {k, 1, 3}], 2]]
];


(* ::Subsubsection::Closed:: *)
(*WeightCalc*)


WeightCalc[finDiff_,wts_,kappa_,type_] := wts Switch[type,1,Exp[-((finDiff/kappa)^2)],2,1./(1.+(finDiff/kappa)^2)];


(* ::Subsubsection::Closed:: *)
(*FinDiffCalc*)


FinDiffCalc[dat_,kers_] := ParallelMap[ListConvolve[#,dat,{2,2,2},0]&,kers]


(* ::Subsection::Closed:: *)
(*AnisoFilterData*)


Options[AnisoFilterData] = {
	AnisoStepTime -> 1, 
	AnisoIterations -> 1, 
	AnisoKernel -> {0.25, 0.5}};

SyntaxInformation[AnisoFilterData] = {"ArgumentsPattern" -> {_, OptionsPattern[]}};

AnisoFilterData[data_, opts:OptionsPattern[]] := AnisoFilterData[data, {1, 1, 1}, opts]

AnisoFilterData[data_, vox_, opts:OptionsPattern[]] := Block[{
	dd, grads, jacTot, tMat, div, dati,
	sig, rho , step, itt, sc, max, tr, cr, ind
	},
	(*for implementation see 10.1002/mrm.20339*)

	(*crop background for speed*)
	{dati, cr} = AutoCropData[data];

	(*get the 4th dimensions on first place *)
	dati = ToPackedArray@N@Transpose[dati];
	max = Max[dati];
	tr = max/10000;
	ind = IdentityMatrix[3];
	sc = Max[vox]/vox;

	(*aniso filter kernel size *)
	{sig, rho} = OptionValue[AnisoKernel];
	step = OptionValue[AnisoStepTime];
	itt = OptionValue[AnisoIterations];

	Do[(*loop over itterrations*)
		(*get the data gradients*)
		grads = ToPackedArray@N[(
			dd = GaussianFilter[#, {1, sc sig}];
			sc (GaussianFilter[dd, 1, #1] & /@ ind)
		) & /@ dati];

		(*calculate the jacobian (aka structure tensor) and smooth it*)
		jacTot = ToPackedArray@N@RotateDimensionsLeft[
			GaussianFilter[#, {1, sc rho}] & /@ Total[
				{#[[1]]^2, #[[2]]^2, #[[3]]^2, #[[1]] #[[2]], #[[1]] #[[3]], #[[2]] #[[3]]} &[Transpose[grads]]
			, {2}]
		];

		(*get the step matrix*)
		tMat = StrucTensCalc[jacTot, tr];

		(*get the time step and calculate divergence of vector field*)
		div = Total[MapThread[GaussianFilter[#1, 1, #2] &, {#, ind}] & /@ 
			RotateDimensionsRight[DivDot[tMat, RotateDimensionsLeft[grads, 2]], 2], {2}];

		(*perform the smoothing step*)
		dati = ToPackedArray@N@Clip[dati + step div, {0, 2} max];
	, {itt}];

	(*output the data*)
	ReverseCrop[Transpose@dati, Dimensions@data, cr]
]


DivDot = Compile[{{t, _Real, 2}, {gr, _Real, 2}}, gr . t
, RuntimeAttributes -> {Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}];


(*step matrix 3 inv(J)/Tr[inv(J)] of structure tensor J {xx,yy,zz,xy,xz,yz}, via the adjugate so no eigenvectors are needed*)
StrucTensCalc = Compile[{{jac, _Real, 1}, {tr, _Real, 0}}, Block[{xx, yy, zz, xy, xz, yz, i1, adj, ta},
	If[Max[jac] < tr, {{0., 0., 0.}, {0., 0., 0.}, {0., 0., 0.}},
		{xx, yy, zz, xy, xz, yz} = jac + {10.^-16, 10.^-16, 10.^-16, 0., 0., 0.};
		adj = {
			{yy zz - yz^2, xz yz - xy zz, xy yz - xz yy},
			{xz yz - xy zz, xx zz - xz^2, xy xz - xx yz},
			{xy yz - xz yy, xy xz - xx yz, xx yy - xy^2}
		};
		ta = adj[[1, 1]] + adj[[2, 2]] + adj[[3, 3]];
		i1 = xx + yy + zz;
		(*rank 1 structure tensor, smooth equally in the plane orthogonal to the gradient*)
		If[ta <= 10.^-14 i1^2,
			1.5 ({{1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}} - {{xx, xy, xz}, {xy, yy, yz}, {xz, yz, zz}}/i1),
			3 adj/ta
		]
	]
], RuntimeAttributes -> {Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}];


(* ::Subsection:: *)
(*HarmonicDenoiseTensor*)


(* ::Subsubsection::Closed:: *)
(*HarmonicDenoiseTensor*)


Options[HarmonicDenoiseTensor] = {
	RadialBasisKernel -> 12,
	TensorFlips -> {1, 1, 1},
	TensorPermutations -> {"x", "y", "z"},
	MaxIterations -> {10, 30},
	RangeFA -> {0.05, 0.4},
	RangeMD -> {1., 2.5},
	Monitor -> False,
	Parallelize -> True
};


SyntaxInformation[HarmonicDenoiseTensor] = {"ArgumentsPattern" -> {_, _, _, _., OptionsPattern[]}};

HarmonicDenoiseTensor[tensI__?ArrayQ, seg_?ArrayQ, vox:{_?NumberQ, _?NumberQ, _?NumberQ}, {}, opts:OptionsPattern[]]:=
	HarmonicDenoiseTensor[tensI, 0 seg, vox, 0, opts]

HarmonicDenoiseTensor[tensI__?ArrayQ, seg_?ArrayQ, vox:{_?NumberQ, _?NumberQ, _?NumberQ}, opts:OptionsPattern[]]:=
	HarmonicDenoiseTensor[tensI, seg, vox, 0, opts]

HarmonicDenoiseTensor[tensI__?ArrayQ, segI_?ArrayQ, vox:{_?NumberQ, _?NumberQ, _?NumberQ}, labs_, OptionsPattern[]]:=Block[{
		sigma, flip, per, itt, rFA, rMD, seg, mon, tensC, denoise,
		tensO, dimT, conO, dimC, ampO, dimA, crop, tens, con, amp, 
		mask, vecN, sel, coor, val, vec, tm, or, tensF
	},

	(*get options*)
	{sigma, flip, per, itt, rFA, rMD, mon}=OptionValue[{RadialBasisKernel, TensorFlips, 
		TensorPermutations,	MaxIterations, RangeFA, RangeMD, Monitor}];

	(*figure out how to loop over the masks, seg is 4D with first index the segmentations*)
	seg = Which[
		ArrayDepth[segI]==3 && labs===0,
		{segI},
		ArrayDepth[segI]==3 && ListQ[labs],
		Transpose@First@SelectSegmentations[segI, labs, False],
		ArrayDepth[segI]==4 && labs===0,
		Transpose[segI],
		ArrayDepth[segI]==4 && ListQ[labs],
		Transpose[segI][[labs]]
	];

	(*remove the masks without voxels*)
	seg = Select[seg, Max[#]>0&];

	If[mon, MonitorFunction["Preparing tensor and masks"]];
	tensF = Transpose[FlipTensorOrientation[tensI, per, flip]];

	(*nothing to denoise, return the oriented tensor with empty maps*)
	If[seg==={}, Return[{Transpose[tensF], Transpose[0. tensI[[1;;3]]], 0. First[tensI]}]];
	(*make cropped data for each muscle*)
	tm = First@AbsoluteTiming[{tensC, val, vec, mask, crop} = Transpose@Table[
		(*crop to maks to speed up*)
		crop = FindCrop[vol, CropPadding -> sigma];
		mask = Normal@ApplyCrop[vol, crop];
		tensC = Normal@Transpose[ApplyCrop[tensF, crop]];
		(*tensorflip is needed because the way the method is implemented*)
		tensC = FlipTensorOrientation[MaskData[tensC, mask], {"z", "y", "x"}];
		{val, vec} = EigensysCalc[tensC];
		(*mask out bad voxels in the tensor based on MD and FA*)
		tensC = TensMat@MaskData[tensC, Mask[{{FACalc[val], rFA}, {1000 ADCCalc[val], rMD}}]];
		{tensC, val, vec, mask, crop}
	, {vol, seg}]];
	If[mon, MonitorFunction[tm, "Preparation time:"]];

	(*paralell map over all muscles and denoise*)
	If[mon, MonitorFunction["Starting denoising"]];
	tm = First@AbsoluteTiming[denoise = If[OptionValue[Parallelize],
		(*no debug output from subkernels*)
		debugDenoise[x___] := 1;
		DistributeDefinitions[HarmonicDenoiseTensorI, MakeGradientLaplacian, debugDenoise,
			MakeRBF, RBFToVectors, VectorsToRBF, SmoothRBF, ToPackedArray,
			FitHarmonicBasis, HarmonicStart, FitLoop, SelectVector, MakeSolver, NullSpaceProjection, 
			GetDiffusionValues, GetDiffC, GetObjectiveGradient, GetGradC,  MakeSolutionMaps,
			sigma, itt, vox];
		(*largest muscles first, the small ones fill the gaps at the end*)
		or = Reverse[Ordering[Total[Flatten[#]]& /@ mask]];
		(*perform the parallel denoise*)
		ParallelMap[HarmonicDenoiseTensorI[{#[[1]], #[[2]]}, #[[3]], vox, {sigma, itt}]&
			, Thread[{tensC, vec[[All, All, All, All, 1]], mask}][[or]]
			, ProgressReporting -> True, Method -> "FinestGrained"][[Ordering[or]]]
		,
		debugDenoise[x___] := DebugPrint["Denoise", x];
		Map[HarmonicDenoiseTensorI[{#[[1]], #[[2]]}, #[[3]], vox, {sigma, itt}]&
			, Thread[{tensC, vec[[All, All, All, All, 1]], mask}]]
	]];
	If[mon, MonitorFunction[tm, "Denoise time:"]];

	(*prepare the output*)
	If[mon, MonitorFunction["Reasembling data"]];
	tm = First@AbsoluteTiming[
		tensO = Transpose[SparseArray[0. tensI]];
		dimT = Dimensions@tensO;
		conO = Transpose[SparseArray[0. tensI[[1;;3]]]];
		dimC = Dimensions@conO;
		ampO = SparseArray[0. First@tensI];
		dimA = Dimensions@ampO;

		(*add result to output*)
		Map[(
			{{{con, amp}, {vecN, sel, coor}}, crop, val, vec} = #;
			tens = ReconstrucTensor[vecN, {val, vec}, sel, coor];
			tensO += ReverseCrop[Transpose[FlipTensorOrientation[tens, {"z", "y", "x"}]], dimT, crop];
			conO += ReverseCrop[con, dimC, crop];
			ampO += ReverseCrop[amp, dimA, crop];
		) &, Thread[{denoise, crop, val, vec}]]
	];
	tensO += MaskData[tensF, 1 - Total[seg]];
	If[mon, MonitorFunction[tm, "Reasemble time:"]];

	(*give the output*)
	{Transpose[tensO], conO, ampO}
]


HarmonicDenoiseTensorI[{tens_, vec_}, mask_, vox_, {sigma_, itt_}]:=Block[{
		G, L, R, coor, sel, map, walls, vecN, 
		vecH, maps, tgl, tr, tt
	},

	(*make gradient and laplace matrixes and the RBF kernels*)
	debugDenoise[{sigma, itt}, "Settings"];
	tt = First@AbsoluteTiming[
		tgl = First@AbsoluteTiming[{{G, L}, coor, sel, map} = MakeGradientLaplacian[mask, vox, sigma]];
		debugDenoise[tgl, "Making G, L matrix"];
		tr = First@AbsoluteTiming[R = MakeRBF[coor, sigma, vox]];
		debugDenoise[tr, "Making R kernels"];
		(*coordinates of the walls in the same units as the gradient*)
		walls = # . DiagonalMatrix[vox / GeometricMean[vox]]& /@ map[[2]];
		(*perform the recon*)
		debugDenoise["starting fitting"];
		{vecN, vecH, maps} = FitHarmonicBasis[{tens, vec}, sel, {G, L, R}, walls, itt];
		maps = MakeSolutionMaps[maps, map];
	];
	debugDenoise[tt, "Total denoise time"];

	{{Transpose[maps[[1;;3]]], maps[[4]]}, {vecN, sel, coor}}
]


(* ::Subsubsection::Closed:: *)
(*MakeGradientLaplacian*)


MakeGradientLaplacian[maski_]:=MakeGradientLaplacian[maski, {1, 1, 1}, 0]

MakeGradientLaplacian[maski_, vox_?VectorQ]:=MakeGradientLaplacian[maski, vox, 0]

MakeGradientLaplacian[maski_, sig_?NumberQ]:=MakeGradientLaplacian[maski, {1, 1, 1}, sig]

MakeGradientLaplacian[mask_, vox_?VectorQ, sig_?NumberQ]:=Block[{
		aDepth, dim, size, const, matI, maskDilated, maskPadded, di, z, y, x, coors, cx, cy, cz, 
		coorsPad, selMask, selMaskC, selCent, selGrad, selLap, coorMask, coorCent, coorGrad, coorLap,
		ix0, ix1, iy0, iy1, iz0, iz1, gx, gy, gz, lx1, lx0, ly1, ly0, lz1, lz0, xx, xy, yx, yy, zx, zy, 
		g, l, lx, ly, lz, ix, iy, iz, G, L
	},

	(*get mask properties*)
	aDepth = ArrayDepth@mask;
	dim = Dimensions@mask;
	size = N[vox] / GeometricMean[N[vox]];
	const = ConstantArray[0, aDepth];
	matI = IdentityMatrix[aDepth];

	(*extend matrix in all directions and dilate mask in each direction if needed*)
	maskDilated = If[sig === 0, mask, Dilation[mask, BoxMatrix[Round[sig/vox]]]];
	maskPadded = (di = ArrayPad[ArrayPad[maskDilated, Thread[{const, #}]], 1];
	Unitize[di + RotateRight[di,#]])& /@ Reverse[matI];

	(*define which points can be selected for which application*)
	selMask = Flatten[mask];(*where the data is*)
	selCent = Flatten[maskDilated];(*where the padded centers are*)
	selMaskC = Pick[selMask, selCent,1];
	selGrad = Flatten[ArrayPad[#, -1]]& /@ maskPadded; (*where the concentrations for the gradients are*)
	selLap = Table[Flatten[ArrayPad[Times@@(RotateRight[di, #]&/@Join[matI, -matI]),-1]], {di, maskPadded}];

	(*make the coordinates for the centers, the x shifted and y shifted cells*)
	Switch[aDepth,
		2,
		{y, x} = dim;
		coors = Flatten[Table[{j, i }, {j, 1, y}, {i, 1, x}], 1];
		cx = Flatten[Table[{j, i }, {j, 1, y}, {i, 1/2, x+1/2}], 1];
		cy = Flatten[Table[{j, i }, {j, 1/2, y+1/2}, {i, 1, x}], 1];
		coorsPad = {cx, cy};,
		3,
		{z, y, x} = dim;
		coors = Flatten[Table[{k, j, i}, {k, 1, z}, {j, 1, y}, {i, 1, x}], 2];
		cx = Flatten[Table[{k, j, i}, {k, 1, z},{j, 1, y},{i, 1/2, x+1/2}], 2];
		cy = Flatten[Table[{k, j, i}, {k, 1, z},{j, 1/2, y+1/2},{i, 1, x}], 2];
		cz = Flatten[Table[{k, j, i}, {k, 1/2, z+1/2},{j, 1, y},{i, 1, x}], 2];
		coorsPad = {cx, cy, cz};
	];

	(*selecet the correct coordinates for visualization*)
	coorMask = Pick[coors, selMask];
	coorCent = Pick[coors, selCent, 1];
	coorGrad = Pick[#[[1]], #[[2]], 1]&/@Transpose[{coorsPad, selGrad}];
	coorLap = Pick[#[[1]], #[[2]], 1]&/@Transpose[{coorsPad, selLap}];

	(*make the Gradient and Laplacien matrix for 2D and 3D, eq. 8 and 9 of 10.1016/j.media.2011.01.005, staggered grid 10.1063/1.1761178*)
	Switch[aDepth

		(*----2D case----*)
		, 2,
		(*band and identiy matrixes for gradient and laplacian matrixes*)
		{ix0, iy0} = SparseArray[IdentityMatrix[#]]&/@{x, y};
		{ix1, iy1} = SparseArray[IdentityMatrix[#+1]]&/@{x, y};
		{gx, gy} = (SparseArray[{Band[{1, 1}]->-1., Band[{1, 2}]->1.}, {#, #+1}]&/@{x, y}) / Reverse[size];
		{lx1, ly1} = (SparseArray[{Band[{1, 1}]->-2., Band[{1, 2}]->1., Band[{2, 1}]->1.}, {#+1, #+1}]&/@{x, y}) / Reverse[size]^2;
		{lx0, ly0} = (SparseArray[{Band[{1, 1}]->-2., Band[{1, 2}]->1., Band[{2, 1}]->1.}, {#, #}]&/@{x, y}) / Reverse[size]^2;

		(*make the matrix for calculating gradient of concentrations for x, y, and z shifted cells*)
		g = Table[
			g = KroneckerProduct[If[i == 2, gy, iy0], If[i == 1, gx, ix0]];
			Pick[Transpose[Pick[Transpose[g], selGrad[[i]], 1]], selMask, 1]
		, {i, 1, 2}];

		(*combine into one matrix, rows are xyz... for easyer vector calculation later*)
		{{xx, xy}, {yx, yy}} = Dimensions/@g;
		G = Flatten[Transpose[SparseArray[ArrayPad[#[[1]], {{0, 0}, #[[2]]}]&/@Transpose[{g, {{0, yy}, {xy, 0}}}]]], 1];

		(*make the laplacian matrixes for all directions of the shifted cells*)
		{lx, ly} = Table[
			{ly, iy, lx, ix} = {{ly0, iy0, lx1, ix1}, {ly1, iy1, lx0, ix0}}[[j]];
			l = Total[Table[KroneckerProduct[If[i == 2, ly, iy], If[i == 1, lx, ix]], {i, 1, 2}]];
			Pick[Transpose[Pick[Transpose[l], selGrad[[j]], 1]], selLap[[j]], 1]
		, {j, 1, 2}];

		(*join all the Laplacians *)
		{{xx, xy}, {yx, yy}} = Dimensions/@{lx, ly};
		L = ArrayPad[lx, {{0, yx}, {0, yy}}]+ArrayPad[ly, {{xx, 0}, {xy, 0}}];

		(*----3D case----*)
		, 3,
		(*band and identiy matrixes for gradient and laplacian matrixes*)
		{ix0, iy0, iz0} = SparseArray[IdentityMatrix[#]]&/@{x, y, z};
		{ix1, iy1, iz1} = SparseArray[IdentityMatrix[#+1]]&/@{x, y, z};
		{gx, gy, gz} = (SparseArray[{Band[{1, 1}]->-1., Band[{1, 2}]->1.}, {#, #+1}]&/@{x, y, z}) / Reverse[size];
		{lx1, ly1, lz1} = (SparseArray[{Band[{1, 1}]->-2., Band[{1, 2}]->1., Band[{2, 1}]->1.}, {#+1, #+1}]&/@{x, y, z}) / Reverse[size]^2;
		{lx0, ly0, lz0} = (SparseArray[{Band[{1, 1}]->-2., Band[{1, 2}]->1., Band[{2, 1}]->1.}, {#, #}]&/@{x, y, z}) / Reverse[size]^2;

		(*make the matrix for calculating gradient of concentrations for x, y, and z shifted cells*)
		g = Table[
			g = KroneckerProduct[If[i == 3, gz, iz0], KroneckerProduct[If[i == 2, gy, iy0], If[i == 1, gx, ix0]]];
			Pick[Transpose[Pick[Transpose[g], selGrad[[i]], 1]], selMask, 1]
		, 	{i, 1, 3}];

		(*combine into one matrix, rows are xyz... for easyer vector calculation later*)
		{{xx, xy}, {yx, yy}, {zx, zy}} = Dimensions/@g;
		G = Flatten[Transpose[SparseArray[ArrayPad[#[[1]], {{0, 0}, #[[2]]}]&/@Transpose[{g, {{0, yy+zy}, {xy, zy}, {xy+yy, 0}}}]]], 1];

		(*make the laplacian matrixes for all directions of the shifted cells*)
		{lx, ly, lz} = Table[
			{lz, iz, ly, iy, lx, ix} = {{lz0, iz0, ly0, iy0, lx1, ix1}, {lz0, iz0, ly1, iy1, lx0, ix0}, {lz1, iz1, ly0, iy0, lx0, ix0}}[[j]];
			l = Total[Table[KroneckerProduct[If[i == 3, lz, iz], KroneckerProduct[If[i == 2, ly, iy], If[i == 1, lx, ix]]], {i, 1, 3}]];
			Pick[Transpose[Pick[Transpose[l], selGrad[[j]], 1]], selLap[[j]], 1]
		, {j, 1, 3}];

		(*join all the Laplacians *)
		{{xx, xy}, {yx, yy}, {zx, zy}} = Dimensions/@{lx, ly, lz};
		L = ArrayPad[lx, {{0, yx+zx}, {0, yy+zy}}]+ArrayPad[ly, {{xx, zx}, {xy, zy}}]+ArrayPad[lz, {{xx+yx, 0}, {xy+yy, 0}}];
	];

	{{G, L}, {coorCent, selMaskC} ,selMask, {coorCent, coorGrad, dim}}
]


(* ::Subsubsection::Closed:: *)
(*MakeRBF*)


MakeRBF[{coor_, sel_}, rad_]:=MakeRBF[{coor, sel}, rad, ConstantArray[1, Length@First@coor]]

MakeRBF[{coor_, sel_}, rad_, vox_]:=Block[{
		first, dim, centers, targets, dist, gauss, deriv, kernels, axis
	},
	(*position of the centers and the voxels in the box around the centers*)
	first = Min /@ Transpose[coor];
	dim = Max /@ Transpose[coor] - first + 1;
	centers = 1 + Reverse[FoldList[Times, 1, Reverse[Rest[dim]]]] . (Transpose[coor] - first);
	targets = Pick[centers, sel, 1];

	(*gaussian and its derivative in mm, eq. 7 of 10.1016/j.media.2011.01.005, per direction 10.5201/ipol.2013.87*)
	{gauss, deriv} = Transpose@Table[
		dist = N[vox[[axis]]] Outer[Subtract, Range[dim[[axis]]], Range[dim[[axis]]]];
		gauss = Exp[-Clip[dist^2 / rad^2, {0., 700.}]];
		{gauss, 2. dist gauss / rad^2}
	, {axis, Length[dim]}];

	(*per vector component x, y, z the derivative in that direction and the gaussian in the others*)
	kernels = Table[ReplacePart[gauss, axis -> deriv[[axis]]], {axis, Length[dim], 1, -1}];

	{centers, targets, kernels, Times @@ dim}
]


(* ::Subsubsection::Closed:: *)
(*RBFToVectors*)


RBFToVectors[amp_, {centers_, targets_, kernels_, size_}]:=Block[{vol, kernel},
	(*place the amplitudes in the box and smooth for each vector component*)
	vol = ConstantArray[0., size];
	vol[[centers]] = amp;
	Transpose[Table[SmoothRBF[vol, Transpose /@ kernel][[targets]], {kernel, kernels}]]
]


(* ::Subsubsection::Closed:: *)
(*VectorsToRBF*)


VectorsToRBF[vec_, {centers_, targets_, kernels_, size_}]:=Block[{vol, comp},
	(*transpose of RBFToVectors, place each component in the box, smooth and sum*)
	Total[Table[
		vol = ConstantArray[0., size];
		vol[[targets]] = vec[[All, comp]];
		SmoothRBF[vol, kernels[[comp]]][[centers]]
	, {comp, Length[kernels]}]]
]


(* ::Subsubsection::Closed:: *)
(*SmoothRBF*)


SmoothRBF[vol_, kernel_]:=Fold[Flatten[Transpose[ArrayReshape[#1, {Length[#2], Length[#1] / Length[#2]}]] . #2]&, vol, kernel]


(* ::Subsubsection::Closed:: *)
(*FitHarmonicBasis*)


FitHarmonicBasis[tv_, sel_, {matG_ ,matL_, rbf_}, walls_, {ittH_, ittG_}]:=Block[{
		tens, vec, d, matGt, solver, start, vecH, vecN, har, amp, 
		tp, th, tg, hisH, hisG
	},

	(*vectorize the data*)
	{tens, vec} = tv;
	d = ArrayDepth[vec] - 1;
	tens = SelectVector[tens, sel, d];
	vec = SelectVector[vec, sel, d];

	If[Total[Flatten@Unitize@tens] === 0,
		(*If tensor only contains 0. retrun original vectors*)
		{vec, vec, {ConstantArray[0., Length@First@matG], ConstantArray[0., Length@First@rbf]}}
		,
		(*harmonic field that best fits the vectors*)
		tp = First@AbsoluteTiming[
			matGt = Transpose[matG];
			solver = MakeSolver[matL];
			start = HarmonicStart[tens, vec, {matG, matGt, matL}, solver, walls];
		];
		debugDenoise[tp, "Prep time h-phase: "];

		(*h phase, fit the harmonic field to the tensors, eq. 13 and 17 of 10.1016/j.media.2011.01.005*)
		th = First@AbsoluteTiming[
			{har, vecH, hisH} = FitLoop[tens, 0. vec, start, {Partition[# . matGt, d]&, matGt . Flatten[#]&}, 
				NullSpaceProjection[matL, #, solver]&, ittH];
		];
		debugDenoise[th, "Fit time h-phase: "];

		(*g phase, add the sources and sinks to the normalized harmonic field, eq. 16 of 10.1016/j.media.2011.01.005*)
		vecH = vecH / Median[Norm /@ vecH];
		tg = First@AbsoluteTiming[
			{amp, vecN, hisG} = FitLoop[tens, vecH, ConstantArray[0., Length@First@rbf], {RBFToVectors[#, rbf]&, VectorsToRBF[#, rbf]&}, 
				Identity, ittG];
		];
		debugDenoise[tg, "Fit time g-phase: "];

		debugDenoise[tp + th + tg, "Total fit time: "];

		debugDenoise[ListLinePlot[{hisH, hisG} / Max[Abs[tens]], 
			ImageSize -> 200, PlotRange -> Full, PlotLabel -> "Diffusion along the vectors"], "Fit per step: "];

		{Normalize/@vecN, Normalize/@vecH, {har, amp}}
	]
]


(* ::Subsubsection::Closed:: *)
(*HarmonicStart*)


HarmonicStart[tens_, vec_, {matG_, matGt_, matL_}, solver_, walls_]:=Block[{
		trust, weight, main, uniform, dif, sol, res, dir, prod, size, old, new, nr
	},
	(*only voxels with a tensor count*)
	trust = N@Unitize[Total[Abs[tens], {2, 3}]];
	weight = Flatten[Transpose[ConstantArray[trust, Length@First@vec]]];

	(*uniform field along the main direction of the muscle*)
	main = trust vec;
	main = First@Eigenvectors[Transpose[main] . main, 1];
	uniform = Join @@ Table[main[[axis]] N[walls[[axis, All, -axis]]], {axis, Length@main}];

	(*difference between the aligned vectors and the uniform field*)
	dif = Flatten[(2. UnitStep[vec . main] - 1.) vec] - matG . uniform;

	(*fit the difference with harmonic fields, conjugate gradients 10.6028/jres.049.044 within a constraint 10.1137/S1064827598345667*)
	res = dir = NullSpaceProjection[matL, matGt . (weight dif), solver];
	sol = 0. res;
	old = res . res;
	nr = 0;
	While[old > 10.^-20 && nr < 10,
		nr++;
		prod = NullSpaceProjection[matL, matGt . (weight (matG . dir)), solver];
		size = old / (dir . prod);
		sol += size dir;
		res -= size prod;
		new = res . res;
		dir = res + (new / old) dir;
		old = new;
	];

	uniform + sol
]


(* ::Subsubsection::Closed:: *)
(*FitLoop*)


FitLoop[tens_, base_, start_, {toVec_, toSol_}, project_, itt_]:=Block[{
		sol, old, point, vec, test, gain, step, mom, momN, his
	},
	(*start values*)
	point = sol = start;
	vec = base + toVec[start];

	(*largest gain of the matrices, power iteration from a fixed random vector*)
	test = project[toSol[BlockRandom[RandomReal[{-1, 1}, Dimensions[vec]], RandomSeeding -> 1]]];
	Do[
		test = project[toSol[toVec[Normalize[test]]]];
		gain = Norm[test];
	, 10];

	(*step size from the gain and the largest curvature of the tensors, 10.1137/080716542*)
	step = Median[Norm /@ vec]^2 / (gain Max[(Max[#] - Min[#])& /@ (Eigenvalues /@ tens)]);

	(*fixed number of gradient ascent steps, eq. 3, 18 and 19 of 10.1016/j.media.2011.01.005, with momentum 10.1137/080716542*)
	mom = 1.;
	his = Table[
		old = sol;
		vec = base + toVec[point];
		sol = project[point + step GetObjectiveGradient[tens, vec, toSol]];
		momN = (1. + Sqrt[1. + 4. mom^2]) / 2.;
		point = sol + (mom - 1.) / momN (sol - old);
		mom = momN;
		GetDiffusionValues[tens, vec]
	, itt];

	{sol, base + toVec[sol], his}
]


(* ::Subsubsection::Closed:: *)
(*SelectVector*)


SelectVector[data_, sel_]:=SelectVector[data, sel, 3]

SelectVector[data_, sel_, d_]:=Pick[Flatten[data, d-1], sel, 1]


(* ::Subsubsection::Closed:: *)
(*NullSpaceProjection*)


NullSpaceProjection[matL_, x_] := x - Transpose[matL] . LinearSolve[matL . Transpose[matL], matL . x, Method->"Pardiso"];

NullSpaceProjection[matL_, x_, sol_] := x - Transpose[matL] . sol[matL . x];


(* ::Subsubsection::Closed:: *)
(*MakeSolver*)


MakeSolver[matL_] := LinearSolve[matL . Transpose[matL], Method->"Pardiso"];


(* ::Subsubsection::Closed:: *)
(*GetDiffusionValues*)


GetDiffusionValues[tens_,vec_]:=Mean[GetDiffC[tens, vec]]


GetDiffC = Compile[{{t,_Real,2}, {v,_Real,1}}, Block[{vv},
	vv = Dot[v, v];
	If[vv == 0., 0., v . t . v/vv]
], RuntimeAttributes->{Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}];


(* ::Subsubsection::Closed:: *)
(*GetObjectiveGradient*)


GetObjectiveGradient[tens_, vec_, toSol_] := -toSol[GetGradC[tens, vec]]


GetGradC = Compile[{{t, _Real, 2}, {v, _Real, 1}}, Block[{vv, tv},
	vv = Dot[v, v];
	tv = Dot[t, v];
	If[vv == 0., v, ((v . tv)v - (vv tv))/vv^2]
], RuntimeAttributes->{Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}];


(* ::Subsubsection::Closed:: *)
(*MakeSolutionMaps*)


MakeSolutionMaps[{con_, amp_}, {coorCent_, coorGrad_, dim_}]:=Block[{
		cc, ca, l1, l2, l3, z, y, x, c1, c2, c3, amap
	},

	cc = Quantile[Abs[con], .75] /. 0.->1.;
	ca = Quantile[Abs[amp], .75] /. 0.->1.;

	Switch[Length@coorGrad,
		(*reconstruct for 2D maps*)
		2,
		{l1, l2} = Length/@coorGrad;
		{y, x} = dim;
		c1 = PadRight[SparseArray[Thread[Ceiling[coorGrad[[1]]]->con[[;;l1]]/cc], {y, x+1}], {y, x}];
		c2 = PadRight[SparseArray[Thread[Ceiling[coorGrad[[2]]]->con[[l1+1;;]]/cc], {y+1, x}], {y, x}];
		amap = SparseArray[Thread[coorCent->amp/ca], {y, x}];
		{c1,c2,amap}
		,
		(*reconstruct for 3D maps *)
		3,
		{l1, l2, l3}=Length/@coorGrad;
		{z, y, x}=dim;
		c1 = PadRight[SparseArray[Thread[Ceiling[coorGrad[[1]]]->con[[;;l1]]/cc], {z, y, x+1}], {z, y, x}];
		c2 = PadRight[SparseArray[Thread[Ceiling[coorGrad[[2]]]->con[[l1+1;;l1+l2]]/cc], {z, y+1, x}], {z, y, x}];
		c3 = PadRight[SparseArray[Thread[Ceiling[coorGrad[[3]]]->con[[l1+l2+1;;l1+l2+l3]]/cc], {z+1, y, x}], {z, y, x}];
		amap = SparseArray[Thread[coorCent->amp/ca], {z, y, x}];
		{c1, c2, c3, amap}
	]
]


(* ::Subsubsection::Closed:: *)
(*ReconstrucTensor*)


ReconstrucTensor[vecN1_, {valI_, vecI_}, sel_, coor_] := Block[{
		cors, dim, vec, tensN, val
	},

	vec = SelectVector[vecI, sel][[All, 2]];
	val = SelectVector[valI, sel];
	tensN = TensVec@MakeTens[vecN1, vec, val];

	cors = Pick[coor[[1]], coor[[2]], 1];
	dim = Drop[Dimensions@valI, -1];
	SparseArray[SparseArray[Thread[cors -> #], dim, 0.]& /@ tensN]
]


(* ::Subsubsection::Closed:: *)
(*MakeTens*)


MakeTens = Compile[{{vecN1, _Real, 1}, {vec2, _Real, 1}, {val, _Real, 1}}, Block[{
		vecN2, vecN3, matE, matL
	},

	(*make vec 2 perpendicualr and find vec 3*)
	vecN2 = Normalize[vec2 - (vec2 . vecN1) vecN1];
	vecN3 = Cross[vecN1, vecN2];

	(*reconstruct the tensor*)
	matE = {vecN1, vecN2, vecN3};
	matL = {{val[[1]], 0., 0.}, {0., val[[2]], 0.}, {0., 0., val[[3]]}};
	Transpose[matE] . matL . matE

], RuntimeAttributes->{Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}];


(* ::Section:: *)
(*End Package*)


End[]

EndPackage[]
