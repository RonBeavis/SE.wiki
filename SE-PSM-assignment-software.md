# Introduction

σε.π is project to try to develop a relatively simple search engine to identify peptides based on MS/MS signals. The project is written in Python 3, with the intent of keeping the code straightforward enough to be used for tutorial purposes.

The following packages must be installed in Python 3:

1. ujson; and
2. scipy.

To run the software:

1. download the file [se-install.zip](http://ftp.thegpm.org/projects/se/install/se-install.zip);
2. unzip the file into an appropriate directory;
3. start a terminal/command window and change directories to the new _se-install_ directory; and
4. enter `>python3 σε.π -d json/default.json -s spectra/spectra.mgf -o results/spectra.tsv`.

This should create the files "spectra.tsv" and "spectra.tsv.summary" in the _results_ directory. The `>` symbol isn't typed by the user: it a conventional stand in for the end of a terminal prompt.

The example file (spectra.mgf) contains 58,587 Q Exactive MS/MS spectra obtained from the tryptic digest of a _Saccharomyces cerevisiae_ sample. You can examine the "spectra.tsv.summary" file for the details of the search parameters used and a short summary of the results. "spectra.tsv" can be opened with any spreadsheet software to examine the PSM assignment results format (described below).

Additional kernel files are available at [http://ftp.thegpm.org/projects/se/kernels/](http://ftp.thegpm.org/projects/se/kernels/) or [ftp://ftp.thegpm.org/projects/se/kernels/](ftp://ftp.thegpm.org/projects/se/kernels/).

<u>Note</u>: the format of invoking Python from the command line can vary between different installations. `>python3` is common in Linux systems, although a version-specific invocation such as `>python35` or `>python3.6` may be used. Windows installations will usually only have one version of Python present and by default use `>python`.

# Things to keep in mind

σε.π uses **neutral monoisotopic molecular masses rounded to the nearest millidalton** for all calculations and for specifying modifications. Therefore, the mass associated with iodoacetamide derivatization of a cysteine residue &mdash;57.021464 Da&mdash; is specified as 57021 mDa.

σε.π uses **kernel files rather than FASTA files** to obtain peptide sequences. A kernel file has some features of an index and a spectrum library but its main purpose is to simplify the task of calculating fragment ion masses and adapting them to the modifications specified for a particular analysis. It also allows for additional information to be passed to the identification at run time about special processing that may be desirable for a particular peptide sequence.

σε.π uses **only one core of your CPU** to carry out PSM assignments. This means that you can run multiple copies of SE simultaneously, so long as your computer has enough memory.

σε.π was **designed for use with data obtained from instruments that can measure parent and fragment ion masses with high accuracy**. It can be used to analyze data from other types of instruments, but the design and testing aimed at producing the best results for high accuracy measurements. Use with inherently low accuracy instruments (_e.g._ LTQ) is not recommended.

# Code organization
The project was designed to execute the identification process in discrete steps. Each step has its methods in separate files:

1. import the parameters for the search (_load_params.py_);
2. read the MS/MS spectra from a file or files (_load_spectra.py_);
3. load the peptide sequence information from a file or files (_load_kernel.py_);
4. perform the identification scoring algorithm (_perform_ids.py_); and
5. output the results and perform statistical filtering (_display_ids.py_).

The sequencing of these steps and passing information from one step to the next is done in the _main()_ method of _σε.π_.

## load_params.py

The work of importing the parameters necessary to make PSM assignments is performed by _load_params()_. This method interprets values entered on the command line. All command line values use a flag identifying the type of value to be entered. The flag is two characters long with the first character a hyphen. The value is then entered, with a space between the value and the flag. For example, the enter a fragment ion mass tolerance window of 10 mDa, the command line would contain `-f 10`.

A list of the command line flags is given here:

`-c` # use C13 isotope-error testing (yes/no)<br />
`-d` # default parameter file (JSON)<br />
`-f` # fragment mass tolerance in mDa (default = 20)<br />
`-F` # minimum peptide frequency (default = 1)<br />
`-h` # show the help page (overrides all other commands)<br />
`-i` # minimum % intensity (default = 20)<br />
`-k` # proteome kernel file list (FILE(,FILE2,FILE3,...))<br />
`-K` # additional kernel file list (FILE(,FILE2,FILE3,...))<br />
`-l` # list names and associated masses in mDa (isos|aas|mods)<br />
`-m` # fixed modifications list (MASS1@X,MASS2@Y ...)<br />
`-o` # output file name <br />
`-p` # parent mass tolerance in ppm (default = 20)<br />
`-s` # spectrum file list (FILE(,FILE2,FILE3,...)<br />
`-S` # additional spectrum file list (FILE(,FILE2,FILE3,...))<br />
`-v` # variable modifications list (MASS1@X,MASS2@Y ...)<br />
`--version` # software version number<br />
`--help` # same as `-h`<br />

The -d flag value is the path name of a method file that contains a set of user-defined default values that can be set up to cover types of searches commonly performed. The file is in JSON format, using a set of predefined keys to identify the associated values. The following example illustrates the structure of these files:

`{`<br />
`"spectra file": "../spectra/human_silac.mgf",`<br />
`"kernel file": "../kernels/human_crap.KR.kernel,../kernels/UP000005640_9606.KR.kernel",`<br />
`"output file": "../results/human.tsv",`<br />
`"fragment mass tolerance": 20,`<br />
`"parent mass tolerance": 20,`<br />
`"mods p": {"C":[57021,57021],"U":[57021,57021],"K":[0,8014],"R":[0,10008]},`<br />
`"mods v": {"M":[15995]},`<br />
`"mods o": {"nt-ammonia":true,"nt-water":true},`<br />
`"minimum peptide frequency": 100,`<br />
`"minimum identified intensity" : 20,`<br />
`"c13": true,`<br />
`"ptm depth": 2,`<br />
`"output valid only": true`<br />
`}`<br />

The values in the method file are replaced by values specified on the command line, with the exception of the `-S` and `-K` flags. In those two cases, the value on the command line is added to the values in the method file. `"spectra file"` and `"kernel file"` values are comma-separated lists of either relative or absolute path names: commas are not permitted in the path names themselves.

## load_spectra.py

The methods in this file are called using _load_spectra()_. The name of a spectrum file is passed to the method and the appropriate file loader is called based on the file name's extension according to the following list:
<table>
<tr>
<td><b>extension</b></td><td><b>method</b></td>
</tr>
<tr>
<td>
'.mgf' or '.mgf.gz'
</td><td>
<i>load_mgf()</i>
</td>
</tr><tr>
<td>'.jsms' or '.jsms.gz'
</td><td>
<i>load_jsms()</i>
</td>
</tr><tr>
<td>'.mzml'
</td><td>
<i>load_mzml()</i>
</td>
</tr></table>
MGF and JSMS files compressed with gzip can be read without decompression (but not mzML files).

Spectra are processed one at a time from the file using the _clean_one()_ method. All m/z values are converted to neutral molecular masses for further processing.

## load_kernel.py

The methods in this file are called by _load_kernel()_. The path to a kernel file is passed to this method and the peptide information stored in the kernel file is loaded, one peptide at a time. Kernel files compressed with gzip can be read without decompression, but reading them is somewhat slower.

The information for each peptide is encoded in JSON-lines format (one JSON object per line). A single line from a kernel file is shown below, with line breaks added to make it easier to read here. All lines contain the same information:

`{`<br />
`"lv": 0,` # indicates that a line is peptide information<br />
`"pm": 1089505,` # neutral mass of the peptide<br />
`"lb": "YBR024W",` # the protein accession number<br />
`"pre": "R",` # residue preceding the peptide<br />
`"post": "Q",` # residue following the peptide<br />
`"beg": 43,` # the protein coordinate for the start of the peptide<br />
`"end": 52,` # the protein coordinate for the end of the peptide<br />
`"seq": "SDNKESPSAR",` # the peptide's sequence<br />
`"ns": [0, 17, 0, 0],` # number of times the peptide has been observed for z=1,2,3,4 respectively<br />
`"bs": [87032, 202059, ... , 844356, 915393],` # neutral mass of b ions<br />
`"ys": [174112, 245149,  ... , 887446, 1002473]` # neutral mass of y ions<br />
`}`<br />

Once a line from the kernel file has been read, the peptide sequence is analyzed to determine all of the possible parent masses that can be generated from the modified versions of the peptide, based on the modifications specified by the "mod v" (variable) and "mod p" (fixed) parameters. A list of spectra within the parent mass tolerance matching each of those possibilities is constructed and each combination of modifications and spectra are checked and the number of fragment masses that match the calculated peptide fragments mass is determined. If the match is above a threshold (&ge; 5), the match is recorded as a potential PSM to be used by _perform_ids()_, which determines the final PSM assignments.

## perform_ids.py

The final work of PSM assignment is carried out using _perform_ids()_. A list of spectra and the kernels associated with each spectrum is passed to the method. The spectra are processed one at a time, with all of the kernels associated with the spectra scored. The kernels with the best score for a spectrum (including the number of fragment ions matched and the fraction of the ion intensity matched) are reported as a list of PSMs.

Identification scoring is based on the results returned by _score_id()_. At the moment, the number of ions and the summed intensity matched by a kernel entry are calculated by this method.

## display_ids.py

An output file is created by a call to _tsv_file()_. The list of PSMs created by _perform_ids()_ is processed one at a time, creating a tab-separated value file using these headings:

`PSM` # a reference number for the PSM<br />
`spectrum` # a reference number for the spectrum<br />
`scan` # the spectrum scan number (if available)<br />
`rt` # the spectrum retention time in seconds (if available)<br />
`m/z` # parent ion m/z value for the spectrum<br />
`z` # parent ion charge for the spectrum<br />
`protein` # accession number for the protein<br />
`start` # protein coordinate for the peptide's first residue<br />
`end` # protein coordinate for the peptide's last residue<br />
`pre` # residue preceding the peptide (protein N-terminus = '[')<br />
`sequence` # peptide sequence<br />
`post` # residue following the peptide (protein C-terminus = ']')<br />
`modifications` # modifications found, in protein coordinates<br />
`ions` # number of ions matched<br />
`score` # modified Fisher exact p value for the PSM<br />
`signal` # percent of ion intensity matched<br />
`dM` # spectrum parent mass - peptide mass<br />
`ppm` # spectrum parent mass - peptide mass in ppm<br />
`n` # number of times the peptide has been observed<br />
`sav` # specified SAV, if present (obtained from kernel)<br />
`rs` # SAV identified, if present (obtained from kernel)<br />
`maf` # SAV minor allele frequency, if present (obtained from kernel)<br />

In addition to the output file, a summary file of search parameters, timings and general information about the PSM assignments is generated and stored in a file with the extension ".summary" appended to the output file path.

The information for converting modification masses to text names is contained in the file "common_mods_md.txt", which is a tab-separated list of modification masses and their associated names. The information in this file can be displayed at any time from the command line by typing `>python3 se.py -l mods`.

