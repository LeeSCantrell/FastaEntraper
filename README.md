# FastaEntraper
Create entrapment (shuffle method) fasta database with customizable decoy space

For proteomics search validation, creation of entrapment databases gives validation of q-value estimates for FDR filtering. There are two levels to entrapment analysis 1) peptide-centric and 2) protein centric. Many methods support one or both of these entrapment searches. Notable deficiences occur when the peptides per protein are significantly different in a decoy database, or other characteristics are changed. This is frequently observed in appendage of Arabadopsis fasta to target fasta databases. When a database contains many isoforms that are of high redundancy, this may cause false estimates of protein grouping or when decoys are created 1:1, creates too many decoy sequences for a given target gene most likely represented by a single gene. 

In addition to validation of q-value estimates, the inclusion of appended sequences can generate a search space expansion evaluator for peptide-centric proteomics algorithms. By enabling a custom entrapment database size (fractions of size of target database), a reliable method for creation of database size sensitivity estimates is afforded. 

FastaEntraper is a tool similar to DecoyPyRat, a sequence shuffling method. Input fasta sequences are split into tryptic peptides and residues prior to the c-terminus are iteratively shuffled to generate tryptic peptides not observed elsewhere in the database (decoy space inclusive, when possible). Invalid candidate peptides e.g., QQQQQQK are discarded from decoy sequences. 

Unlike DecoyPyRat, fractional database expansion is permitted. Fractions of size of database selection with replacement allowed is possible. By using adequately sized target databases and decoy appendage, the decoy database appendix is approximately equal in peptides per protein composition and has size matching to enable high quality q-value estimate validation. 

Documentation for use of FastaEntraper is available in the script helper function. 
