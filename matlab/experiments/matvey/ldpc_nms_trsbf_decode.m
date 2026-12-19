function [bits, nmsIterations, trsbfIterations] = ldpc_nms_trsbf_decode( ...
    llr, bg, Zc, nmsLimit, trsbfLimit, threshold, alpha)
%LDPC_NMS_TRSBF_DECODE Apply NMS followed by TRSBF to 5G NR channel LLRs.
% llr contains E transmitted-bit LLRs per column, in codeword order.
% Positive LLR favors zero. E must be divisible by Zc.
% bg is the base graph (1 or 2), and Zc is the NR lifting size.
% Assumes the same rate matching as ldpc_simulate: the first E encoder
% output bits are transmitted in order. The suffix is treated as erased.
% The soft NMS output seeds TRSBF and supplies its flip scores.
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
[bits, trsbfIterations] = ldpc_trsbf_decode( ...
    soft(1:size(H,2),:),H,K,trsbfLimit,threshold);
end
