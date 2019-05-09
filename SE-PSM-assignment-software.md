SE is project to try to develop a relatively simple search engine to identify peptides based on MS/MS signals. The project is written in Python 3, with the intent of keeping the code straightforward enough to be used for tutorial purposes. 

The project was designed to execute the identification process in discrete steps. Each step has its methods in separate files:

1. import the parameters for the search (_load_params.py_);
2. read the MS/MS spectra from a file or files (_load_spectra.py_);
3. load the peptide sequence information from a file or files (_load_kernel.py_);
4. perform the identification scoring algorithm (_perform_ids.py_); and
5. output the results and perform statistical filtering (_display_ids.py_).

The sequencing of these steps and passing information from one step to the next is done in the main() method of _se.py_.