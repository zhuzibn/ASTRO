% Default ASTRO run; use astro_run(config, output_file) for editable parameters.
clearvars -except astro_output_file;clc;close all;
if ~exist('astro_output_file','var') || isempty(astro_output_file)
    astro_output_file='final.mat';
end
astro_result=astro_run(astro_default_config(),astro_output_file);
fprintf('ASTRO production result saved to %s\n',astro_result.provenance.output_file);
