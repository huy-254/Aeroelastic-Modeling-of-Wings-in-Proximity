clear; clc; close all

p = parameters();

model = pre_process(p);
write_cmd(p, model);
run_adams(p);
post_process(p);
