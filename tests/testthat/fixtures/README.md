# Test fixtures

* `ldproxy_*.txt`: saved LDlink LDproxy responses, so the LDlink tests run offline.
* `regenie_test_bin_out_firth_Y1.regenie`: the binary-trait example output shipped
  with REGENIE (https://github.com/rgcgithub/regenie, `example/`; MIT licence).
* `saige_example_binary.txt`, `saige_example_binary_chrX.txt`: the binary-trait
  example outputs shipped with SAIGE (https://github.com/saigegit/SAIGE,
  `extdata/output/example_binary.SAIGE.vcf.genotype.txt` and `.chrX.txt`;
  GPL (>= 2)).

They are used unchanged, to check that `standardise_sumstats()` reproduces each
tool's own -log10 P.
