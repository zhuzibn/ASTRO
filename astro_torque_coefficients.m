function [BDSOTRE, BDSOTTM, BFSOTRE, BFSOTTM, ...
        BDSTTRE, BDSTTTM, BFSTTRE, BFSTTTM] = ...
        astro_torque_coefficients(config, hbar)
%ASTRO_TORQUE_COEFFICIENTS Calculate independently gated LLGS fields.
%   Returned damping-like and field-like coefficients are in tesla.

sot_base_re = hbar/2*config.thetaSH*config.jcSOT ...
    /(config.msRE*config.tz);
sot_base_tm = hbar/2*config.thetaSH*config.jcSOT ...
    /(config.msTM*config.tz);
BDSOTRE = config.SOT_DLT*sot_base_re;
BDSOTTM = config.SOT_DLT*sot_base_tm;
BFSOTRE = config.SOT_FLT*config.chi*sot_base_re;
BFSOTTM = config.SOT_FLT*config.chi*sot_base_tm;

stt_base_re = hbar/2*config.etaSTT*config.jcSTT ...
    /(config.msRE*config.tz);
stt_base_tm = hbar/2*config.etaSTT*config.jcSTT ...
    /(config.msTM*config.tz);
BDSTTRE = config.STT_DLT*stt_base_re;
BDSTTTM = config.STT_DLT*stt_base_tm;
BFSTTRE = config.STT_FLT*config.chiSTT*stt_base_re;
BFSTTTM = config.STT_FLT*config.chiSTT*stt_base_tm;
end
