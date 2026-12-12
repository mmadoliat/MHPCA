# run_all.R -- regenerates every Section 6 / Appendix C figure and table of sim_bundle_v2 from data/.
# Run from the bundle root:  Rscript code/run_all.R   (needs ggplot2 >= 3.5, data.table, patchwork)
# data/onerep_set05_rep068.rds comes from code/one_rep_all.R, run on raj:
#   module load R/4.2.2; export R_LIBS_USER=$HOME/R/raj-4.2.2; Rscript one_rep_all.R 5 68 onerep_set05_rep068.rds
# (needs sfpca_nc.R in the working directory; ~20 min on one core). The per-replicate metrics in data/ come from
# sim_task.R / sim_task_base.R / sim_task_sfpca.R / sim_task_hpcaw.R run with run_array.sh / run_base.sh / run_sfpca.sh.
source("code/make_fig61.R")
source("code/make_tables.R")
source("code/make_appendix_figs.R")
source("code/make_onerep_figs.R")
