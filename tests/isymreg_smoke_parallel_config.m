function isr = isymreg_smoke_parallel_config(isr)

isr = isymreg_smoke_project_sample_config(isr);
isr.runcontrol.pop_size = 20;
isr.runcontrol.num_gen = 2;
isr.selection.tournament.size = 10;
isr.runcontrol.parallel.enable = true;
isr.runcontrol.parallel.auto = false;
isr.runcontrol.parallel.autosize = false;
isr.runcontrol.parallel.numWorkers = 2;
