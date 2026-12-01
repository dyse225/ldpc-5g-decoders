% Independent scalar reference, explicitly builds every candidate (eq. 12).
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','..'));
rng(202312,'twister');
H = sparse(ismember(mod((0:72)-(0:72)',73),[17 33 34 45 53 59 63 66 68]));
r = 1+randn(73,128);
r(:,1) = 1;
r(1:10,2) = 0;
for T = [1 5 10]
    [actual, it] = ldpc_trsbf_decode(r,H,73,45,T);
    for f = 1:size(r,2)
        z = r(:,f)<0;
        flips = 0;
        while flips<45
            s = mod(H*double(z),2);
            if ~any(s), break; end
            B = find(H.'*s>=T);
            if isempty(B), break; end
            candidates = repmat(z,1,numel(B));
            idx = sub2ind(size(candidates),B(:)',1:numel(B));
            candidates(idx) = ~candidates(idx);
            distances = sum((r(:,f) - (1-2*double(candidates))).^2,1);
            [~,choice] = min(distances);
            z = candidates(:,choice);
            flips = flips+1;
        end
        assert(isequal(int8(z),actual(:,f)) && flips==it(f));
    end
end
disp('Literal Euclidean reference passed.');
p = ldpc_default_params();
p.algorithm = 'trsbf'; p.maxFrames = 16; p.batchSize = 8; p.EbN0dB = 3;
res = ldpc_simulate(p);
assert(res.numFrames==16 && res.avgIter<=p.maxIter);
