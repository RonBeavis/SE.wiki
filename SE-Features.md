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

With these instructions, first K and peptide N-terminal ([) residues will be checked with the fixed modification _229163_ and then it will be checked with only the K residue modified. This type of testing is much faster than using variable modifications to do the job.