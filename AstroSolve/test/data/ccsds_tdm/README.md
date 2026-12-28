# CCSDS TDM examples

The KVN example messages of CCSDS 503.0-B-2, *Tracking Data Message* (Blue Book, June 2020, with
Technical Corrigendum 1), annex E, figures E-1 to E-20 and E-22, one file per figure (`e09.tdm`
is figure E-9). They were extracted from the PDF published at
<https://public.ccsds.org/Pubs/503x0b2c1.pdf> with `pdftotext -raw`, which keeps each record on
one line, and the page headers and footers were removed. Nothing else was changed.

Figures E-21 and E-23 are XML, which the reader does not read, and are not here.

`test_correctness_tdm_io.jl` reads every file, checks the values of the data Epicycle reads, and
checks that the one warning each read gives names what the file holds that Epicycle does not use.
