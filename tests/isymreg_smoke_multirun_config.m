function isr = isymreg_smoke_multirun_config(isr)

isr = isymreg_smoke_project_sample_config(isr);
isr.runcontrol.pop_size = 12;
isr.runcontrol.num_gen = 1;
isr.runcontrol.runs = 2;
isr.runcontrol.suppressConfig = true;
