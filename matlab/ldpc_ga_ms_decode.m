function [bits, iters, q] = ldpc_ga_ms_decode(llr,H,Z,K,maxIter,gamma,beta,widths,termination)
% Ren et al., GA-MS, eq. (8) and Algorithms 1-2. Columns are frames.
% llr includes punctures. widths = [] or [B_VN B_CN B_f].
% q is returned in LLR units, including for fixed-point decoding.
arguments
    llr (:,:) double {mustBeReal,mustBeFinite}
    H (:,:)
    Z (1,1) double {mustBePositive,mustBeInteger}
    K (1,1) double {mustBePositive,mustBeInteger}
    maxIter (1,1) double {mustBePositive,mustBeInteger}
    gamma (1,1) double {mustBeInteger,mustBeGreaterThanOrEqual(gamma,2)}
    beta (1,1) double {mustBeNonnegative,mustBeFinite}
    widths double {mustBeInteger,mustBeNonnegative} = []
    termination (1,1) string {mustBeMember(termination,["max","early"])} = "max"
end
[M,N] = size(H);
assert(size(llr,1)==N && K<=N && mod(M,Z)==0 && mod(N,Z)==0);
assert(all(nonzeros(H)==1),'H must be binary.');
H = sparse(double(H));
B = size(llr,2);
q = llr;
scale = 1;
lut = [];
fixed = ~isempty(widths);
if fixed
    assert(numel(widths)==3 && all(widths(1:2)>widths(3)) && ...
        widths(1)>=widths(2) && widths(1)<=10 && widths(2)>=2, ...
        'Expected [B_VN B_CN B_f], 2 <= B_CN <= B_VN <= 10, B_f < B_CN.');
    scale = 2^widths(3);
    vnMax = 2^(widths(1)-1)-1;
    cnMax = 2^(widths(2)-1)-1;
    q = clip(round(scale*llr),vnMax);
    % Eq. (11): beta shifts the rounded correction in integer units.
    a = (0:vnMax)'/scale;
    correction = log1p(exp(-abs(a-a'))) - log1p(exp(-(a+a')));
    lut = max(0,min((0:vnMax)',0:vnMax)-floor(scale*correction+beta+0.5));
end

% Explicit H already contains the QC shifts. Each column occurs at most
% once in one layer, so indexed reads/writes implement both rotations.
indices = cell(M/Z,1);
messages = cell(M/Z,1);
for layer = 1:M/Z
    rows = (layer-1)*Z+(1:Z);
    [col,row] = find(H(rows,:).');
    degree = numel(col)/Z;
    assert(degree>=2 && all(accumarray(row,1,[Z 1])==degree) && ...
        numel(unique(col))==numel(col),'Invalid QC layer.');
    indices{layer} = reshape(col,degree,Z);
    messages{layer} = zeros(numel(col),B);
end

active = 1:B;
iters = zeros(1,B);
for iteration = 1:maxIter
    if isempty(active), break; end
    for layer = 1:M/Z
        idx = indices{layer};
        d = size(idx,1);
        t = q(idx(:),active)-messages{layer}(:,active);
        if fixed, t = clip(t,vnMax); end
        t = reshape(t,d,[]);
        [m,pos] = mink(abs(t),min(gamma,d),1);
        % Only the edge of the first minimum omits m1 (Algorithm 2).
        normal = m(1,:);
        critical = m(2,:);
        for j = 2:size(m,1)
            normal = combine(normal,m(j,:),lut);
            if j>2
                critical = combine(critical,m(j,:),lut);
            end
        end
        if fixed
            normal = min(normal,cnMax);
            critical = min(critical,cnMax);
        else
            normal = max(normal-beta,0);
            critical = max(critical-beta,0);
        end
        mag = repmat(normal,d,1);
        mag(pos(1,:) + d*(0:size(t,2)-1)) = critical;
        signs = 1-2*(t<0);
        r = signs .* (prod(signs,1).*mag);
        updated = t+r;
        if fixed, updated = clip(updated,vnMax); end
        q(idx(:),active) = reshape(updated,numel(idx),[]);
        messages{layer}(:,active) = reshape(r,numel(idx),[]);
    end
    iters(active) = iteration;
    if termination=="early"
        active = active(any(mod(H*double(q(:,active)<0),2),1));
    end
end
bits = int8(q(1:K,:)<0);
q = q/scale;
end

function out = combine(a,b,lut)
if isempty(lut)
    out = min(a,b)+log1p(exp(-(a+b)))-log1p(exp(-abs(a-b)));
else
    out = lut(1+a+size(lut,1)*b);
end
end

function out = clip(x,limit)
out = max(-limit,min(x,limit));
end
