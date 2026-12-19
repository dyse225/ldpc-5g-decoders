function [bits, nmsIterations, trsbfIterations] = ldpc_nms_trsbf_decode( ...
    llr, bg, Zc, nmsLimit, trsbfLimit, threshold, alpha, options)
%LDPC_NMS_TRSBF_DECODE Apply NMS followed by TRSBF to 5G NR channel LLRs.
% llr contains E transmitted-bit LLRs per column, in codeword order.
% Positive LLR favors zero. E must be divisible by Zc.
% bg is the base graph (1 or 2), and Zc is the NR lifting size.
% Assumes the same rate matching as ldpc_simulate: the first E encoder
% output bits are transmitted in order. The suffix is treated as erased.
% TRSBF starts from the NMS hard decision in both modes.
% MetricSource is 'nms' (default) or 'channel' for the flip metric.
% trsbfLimit = 0 returns the hard decisions of NMS (no flips).
% Iteration outputs contain one count per block, separately for each stage.
arguments
    llr (:,:) double {mustBeReal,mustBeFinite}
    bg (1,1) double {mustBeMember(bg,[1 2])}
    Zc (1,1) double {mustBeInteger,mustBePositive,mustBeFinite}
    nmsLimit (1,1) double {mustBeInteger,mustBePositive}
    trsbfLimit (1,1) double {mustBeInteger,mustBeNonnegative}
    threshold (1,1) double {mustBeInteger,mustBePositive}
    alpha (1,1) double {mustBePositive,mustBeLessThanOrEqual(alpha,1)} = 0.75
    options.MetricSource (1,1) string {mustBeMember(options.MetricSource,["nms" "channel"])} = "nms"
end

infoCols = [22 10];
outputCols = [66 50];
K = infoCols(bg)*Zc;
N = outputCols(bg)*Zc;
[E, blocks] = size(llr);
assert(E >= K+2*Zc && E <= N && mod(E,Zc)==0, ...
    'E must be divisible by Zc and between K+2*Zc and N.');
H = nr_ldpc_pcm(bg,Zc,E);

% The toolbox restores the leading 2*Zc punctured bits internally.
rateRecovered = [llr; zeros(N-E,blocks)];
[soft, nmsIterations] = nrLDPCDecode(rateRecovered,bg,nmsLimit, ...
    'Algorithm','Normalized min-sum','ScalingFactor',alpha, ...
    'OutputFormat','whole','DecisionType','soft','Termination','early');

% TRSBF uses the leading punctured bits followed by the E transmitted bits.
assert(size(soft,1)==N+2*Zc, 'Unexpected whole-codeword output size.');
soft = soft(1:size(H,2),:);
initialBits = soft < 0;
metricLlr = soft;
if options.MetricSource == "channel"
    metricLlr = [zeros(2*Zc,blocks); llr];
end
[bits, trsbfIterations] = ldpc_trsbf_decode( ...
    metricLlr,H,K,trsbfLimit,threshold,initialBits);
end
