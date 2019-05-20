SE has a set of features meant to cover common cases found in proteomics MS/MS work.

### Multiple sets of fixed modifications

Many types of quantitative measurements in proteomics involve labeling two or more samples in some manner that will result in a signal that allows the differentiation of the samples if they are mixed together. This treatment can be _in vitro_ derivatization of peptides with tags (_e.g._, TMT, ITRAQ) or _in vivo_ stable isotope labels (_e.g._, SILAC). Many experiments are performed so that the extent of labeling is as nearly complete as possible.

To facilitate this type of experiment, SE allows the user to specify more than one set of fixed residue modifications. For example, in a SILAC experiment where one sample is unlabeled and the other has labeled with heavy lysine and arginine, the fixed modification specification in a JSON method file would look like:

`"mods p": {"C":[57021,57021],"U":[57021,57021],"K":[0,8014],"R":[0,10008]},`

The first set of fixed modifications applied is _57021_ at C and U residues and _0_ at K and R. Once this set has been tested, the second set applied is _57021_ and C and U residues and _8014_ at K and _10008_ at R. To specify the same thing on the command line, use the following with the `-p` flag:

`-p 57021@C,57021@U,0@K,0@R,57021@C,57021@U,8014@K,10008@R`

Any number of fixed modification sets can be applied. Be sure to balance the modifications between different rounds: if you are specifying a modification on residue X in one set, it must be specified in all sets. A value of _0_ is a placeholder: it is interpreted as an unmodified residue.

Another common application of this style of searching is to assess the extent of labeling. For example, a set of fixed modifications to check the extent of labeling for TMT6 would be:

`"mods p": {"C":[57021,57021],"U":[57021,57021],"K":[229163,229163],"[":[229163,0]},`

With these instructions, first K and peptide N-terminal ( [ ) residues will be checked with the fixed modification _229163_ and then it will be checked with only the K residue modified. This type of testing is much faster than using variable modifications to do the job.

### Protein N-terminal acetylation

When proteins are assembled by a ribosome, the first few residues may be removed almost immediately and an acetyl group added to the N-terminal amino group. Even when the sequence is left intact, an acetyl residue may added to the N-terminal methionine residue. SE checks for this type of modification using the following algorithm:

1. if a peptide's N-terminal protein coordinate is &le; 3; and
2. the peptide's N-terminal residue is not one of L, I, F, W, Q, Y, H, K, or R; then
3. the peptide is checked with and without an N-terminal acetylation.

In addition to checking for this modification, this feature correctly deals with the case in which a fixed modification has been specified for peptide N-termini.

### Peptide ammonia-loss at Q and carbamidomethyl-modified C residues

When proteins have been cleaved into peptides, if the peptide's N-terminal residue is a glutamine, the residue will cyclize into pyroglutamic acid by a first-order rate reaction. If the N-terminal residue is cysteine that has been derivatized using iodoacetamide, it will undergo a similar reaction.

The user can test for the extent of these reactions using the following setting:

`"mods o": {"nt-ammonia":true},`

When `true`, the peptide will be checked with and without ammonia loss. Setting this parameter to `false` will turn off this test

In addition to checking for this modification, this feature correctly deals with the case in which a fixed modification has been specified for peptide N-termini.

### Peptide water-loss at E

When proteins have been cleaved into peptides, if the peptide's N-terminal residue is a glutamic acid, the residue may cyclize into pyroglutamic acid in the ion source prior to measurement.

The user can test for the extent of this reaction using the following setting:

`"mods o": {"nt-water":true},`

When `true`, the peptide will be checked with and without water loss. Setting this parameter to `false` will turn off this test.

In addition to checking for this modification, this feature correctly deals with the case in which a fixed modification has been specified for peptide N-termini.

### Monoisotopic peak identification errors

A peptide does not have a single mass: instead there is an envelope of masses caused by the presence of naturally-occurring isotopes in the sequence. Because of the chemical composition of peptides, the largest contributor to this envelope is the presence of <sup>13</sup>C in the molecule (1.1% of C atoms are <sup>13</sup>C). The additional peaks in the mass spectrum of a peptide (each about 1 Da apart) are conventionally labeled by the number of <sup>13</sup>C atoms in a peak, with A0 (all <sup>12</sup>C), A1 (1 <sup>13</sup>C), A2 (2 <sup>13</sup>C), etc. Raw data peak finding software tries to find and report the A0 peak, but occasionally an error is made and the A1 peak is reported. 

To compensate for this effect, the following command allows SE to check for the A0 and A1 peaks, without having to relax the parent ion mass tolerance:

`"c13": true,`

It is recommended that this setting be `true` in most general use. Unless unusual care has been taken when performing the experiment, this type of error can affect a significant fraction of MS/MS parent ion assignments.


### Sequence motif-based modifications

Many protein post-translational modifications have been observed to occur when a particular pattern of amino acids occurs in a sequence. This type of pattern is frequently referred to as a sequence motif. For example, N-glycosylation only occurs at asparagine (N) residues that conform to the motif

.*N[^P][ST].* (in words: N, followed by any residue other than P, followed by S or T).

The file _load_kernal.py_ contains a method to test peptide sequences and adjust the modifications tested based on the presence of particular motifs, _check_motifs()_. The initial version of this method tests for two motifs: "G.PG" and "NG". If two "G.PG" motifs are present in a peptide, the variable modification 15995@P is added to the list for that peptide, to detect the presence of hydroxyproline. If the "NG" motif is found, the peptide is checked for asparagine deamidation (984@N). If either of these modifications is present in the user defined variable modification list, the motif testing is ignored.

### Frequency-based survey screening

Peptides are not detected uniformly in proteomics studies: some peptides are found much more often than others in the same protein sequence. The reason why this happens depends on many factors, but from a practical point of view it can be helpful to quickly screen a data set for the peptides known to be the most abundant. When each kernel peptide sequence is read, the number of times it has been identified in GPMDB is loaded at the same time. If desired, you can use this parameter

`"minimum peptide frequency": 1000,` (or from the command line `-F 1000`)

to set the minimum frequency of observation you want to allow in a particular search, in this case the peptide should have been identified at least 1,000&times;. This may seem like a large number, but there are &gt; 8,000,000,000 PSMs in GPMDB, making even 1,000&times; really not very stringent. When performing proteomics data analysis, always remember that the things you are most likely to detect are the things that have been most frequently observed by other investigators.

### Parent ion mass windowing

When a user sets the parent ion mass tolerance for a search (_e.g._ &plusmn; 20 ppm), they are using their experience and intuition to limit the search to a range of parent ion mass accuracies very likely to encompass all of the measurements. In practice, modern high resolution instruments can measure the parent ion mass to an accuracy much better than &plusmn; 20 ppm, but a combination of systematic errors can move the parent ion mass accuracy distribution away from being centered at 0 ppm in any particular experiment.

Using a parent ion mass accuracy that is much larger than the actual distribution can artificially inflate the number of false positive assignments in a result set, because the number of false positives per ppm is approximately the same across a limited tolerance range. Therefore, a result set created using &plusmn; 20 ppm will have twice as many false positives as a result set created using &plusmn; 10 ppm.

SE makes it easy to compensate for this effect by automatically finding the best range of mass accuracy in a result set. This windowing is performed in _display_ids.py_ using the _find_limits()_ method. The mass accuracy window determined by this algorithm is used to limit the results recorded in the output file. This limiting process applies the same accuracy window to parents determined from either A0 or A1 peaks.

![Parent ion windowing example](https://github.com/RonBeavis/SE/blob/master/img/windowing.png)

Figure 1. Parent ion mass accuracy distribution for &plusmn; 20 pm and the window selected by the algorithm (in yellow).

### Redundant peptide acceleration

Even in protein sequence collections that are considered to be _non-redundant_, there will be some peptides that are repeated. This feature detects repeated peptides and tracks them without repeating their analysis, taking care to deal with positional modifications properly. Therefore, the run-time for any collection of kernels will scale as less than what would be expected based on the total number of kernels in the collection. This behavior can reduce the time required for the calculation significantly when testing multi-species kernel collections.
