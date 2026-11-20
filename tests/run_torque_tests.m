% Deterministic ASTRO LLGS torque checks.
%
% Batch command:
%   matlab -batch "run('tests/run_torque_tests.m')"

torque_test_script = mfilename('fullpath');
tests_dir = fileparts(torque_test_script);
repo_root = fileparts(tests_dir);
addpath(repo_root);

assert_torque_flags_are_independent();
assert_explicit_ll_matches_implicit_gilbert();

fprintf('ASTRO deterministic LLGS torque checks passed.\n');

function assert_torque_flags_are_independent()
constantfile;
[~,base] = astro_validate_config(astro_default_config());
base.jcSOT = 2e11;
base.jcSTT = 1e11;
base.chi = 0.5;
base.chiSTT = -0.3;

sot_base_re = hbar/2*base.thetaSH*base.jcSOT/(base.msRE*base.tz);
sot_base_tm = hbar/2*base.thetaSH*base.jcSOT/(base.msTM*base.tz);
stt_base_re = hbar/2*base.etaSTT*base.jcSTT/(base.msRE*base.tz);
stt_base_tm = hbar/2*base.etaSTT*base.jcSTT/(base.msTM*base.tz);

for dlt_enabled = 0:1
    for flt_enabled = 0:1
        config = base;
        config.SOT_DLT = dlt_enabled;
        config.SOT_FLT = flt_enabled;
        config.STT_DLT = dlt_enabled;
        config.STT_FLT = flt_enabled;
        [BDSOTRE, BDSOTTM, BFSOTRE, BFSOTTM, ...
            BDSTTRE, BDSTTTM, BFSTTRE, BFSTTTM] = ...
            astro_torque_coefficients(config, hbar);

        assert_close(BDSOTRE, dlt_enabled*sot_base_re, ...
            'RE damping-like SOT flag changed.');
        assert_close(BDSOTTM, dlt_enabled*sot_base_tm, ...
            'TM damping-like SOT flag changed.');
        assert_close(BFSOTRE, flt_enabled*base.chi*sot_base_re, ...
            'RE field-like SOT flag changed.');
        assert_close(BFSOTTM, flt_enabled*base.chi*sot_base_tm, ...
            'TM field-like SOT flag changed.');
        assert_close(BDSTTRE, dlt_enabled*stt_base_re, ...
            'RE damping-like STT flag changed.');
        assert_close(BDSTTTM, dlt_enabled*stt_base_tm, ...
            'TM damping-like STT flag changed.');
        assert_close(BFSTTRE, flt_enabled*base.chiSTT*stt_base_re, ...
            'RE field-like STT flag changed.');
        assert_close(BFSTTTM, flt_enabled*base.chiSTT*stt_base_tm, ...
            'TM field-like STT flag changed.');
    end
end
end

function assert_explicit_ll_matches_implicit_gilbert()
alpha = 0.17;
gamma = 1.760859644e11;
m = [0.2, -0.3, sqrt(0.87)];
field = [0.4, -0.2, 0.7];
p_sot = [0, 1, 0];
p_stt = [1, 0, 0];
sot_dlt = 0.031;
sot_flt = -0.014;
stt_dlt = 0.022;
stt_flt = 0.009;

gilbert_rhs = -cross(m, field) ...
    - stt_dlt*cross(m, cross(m, p_stt)) ...
    + stt_flt*cross(m, p_stt) ...
    - sot_dlt*cross(m, cross(m, p_sot)) ...
    + sot_flt*cross(m, p_sot);
cross_m = [0, -m(3), m(2); m(3), 0, -m(1); -m(2), m(1), 0];
expected = (eye(3) - alpha*cross_m) \ (gamma*gilbert_rhs(:));

scale = gamma/(1 + alpha^2);
[kx, ky, kz] = atomgpurk4(m(1), m(2), m(3), ...
    p_sot(1), p_sot(2), p_sot(3), p_stt(1), p_stt(2), p_stt(3), ...
    scale, alpha, 1e-15, field(1), field(2), field(3), ...
    sot_dlt, sot_flt, stt_dlt, stt_flt);
assert_close([kx; ky; kz], expected, ...
    'Explicit LL kernel no longer matches the implicit Gilbert equation.');
end

function assert_close(actual, expected, message)
tolerance = 1e-13*max(1, max(abs(expected(:))));
if ~isequal(size(actual), size(expected)) || ...
        any(abs(actual(:) - expected(:)) > tolerance)
    error(message);
end
end
