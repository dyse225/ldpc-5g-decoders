function [bits, iterations] = ldpc_trsbf_decode(llr, H, K, maxIter, threshold, initialBits)
% Addi et al. (2023), Algorithm 2. Positive LLR favors bit zero.
% llr supplies the flip metric. initialBits defaults to the LLR hard decision.
arguments
    llr (:,:) double {mustBeReal,mustBeFinite}
    H (:,:)
    K (1,1) double {mustBeInteger,mustBePositive}
    maxIter (1,1) double {mustBeInteger,mustBeNonnegative}
    threshold (1,1) double {mustBeInteger,mustBePositive}
    initialBits (:,:) logical = llr < 0
end
n = size(H,2);
assert(size(llr,1)==n && K<=n, 'Incompatible codeword lengths.');
H = sparse(double(H));
assert(all(nonzeros(H)==1), 'Expected a binary parity-check matrix.');
assert(isequal(size(initialBits),size(llr)), 'Initial bits must match the LLR array size.');
z = initialBits;
syndrome = logical(mod(H * double(z),2));
iterations = zeros(1,size(z,2));
active = find(any(syndrome,1));
for p = 1:maxIter
    if isempty(active), break; end
    eligible = H.' * double(syndrome(:,active)) >= threshold;
    % For channel LLRs on AWGN, the score is proportional to the distance change.
    score = llr(:,active) .* (1 - 2*double(z(:,active)));
    score(~eligible) = Inf;
    [best, k] = min(score,[],1);
    hasCandidate = isfinite(best);
    active = active(hasCandidate);
    k = k(hasCandidate);
    if isempty(active), break; end
    idx = sub2ind(size(z),k,active);
    z(idx) = ~z(idx);
    iterations(active) = p;
    syndrome(:,active) = xor(syndrome(:,active),logical(H(:,k)));
    active = active(any(syndrome(:,active),1));
end
bits = int8(z(1:K,:));
end
