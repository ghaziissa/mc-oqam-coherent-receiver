function out = example_single_frame()
%EXAMPLE_SINGLE_FRAME Run one default frame and print the summary.
setup_receiver();
cfg = default_configuration();
cfg.verbose = true;
out = simulate_and_receive(cfg);
end
