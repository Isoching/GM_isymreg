function isr = isymreg_demo_config(isr)

isr.runcontrol.pop_size = 80;
isr.runcontrol.num_gen = 100;
isr.runcontrol.verbose = 25;

isr.selection.tournament.size = 2;

isr.fitness.fitfun = @isymreg_harmonic_fitness;

x=linspace(-pi,pi,61)';
isr.userdata.x = x;
isr.userdata.y = sin(x) + 0.5*cos(2*x);
isr.userdata.name = 'Harmonic Oscillation';

isr.nodes.inputs.num_inp = 1;

isr.nodes.const.p_ERC = 0.2;
isr.nodes.const.range = [-3 3];
isr.nodes.const.num_dec_places = 2;

isr.treedef.max_depth = 8;

isr.treedef.max_mutate_depth = 5;

isr.genes.multigene = false;

isr.nodes.functions.name = {'times','minus','plus','sin','cos'};
