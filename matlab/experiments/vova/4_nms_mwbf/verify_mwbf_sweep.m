function verify_mwbf_sweep()
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','..','..'),fullfile(here,'decoder'),'-begin');
rng(5501,'twister');
for bg = 1:2
    Zs = [24 52]; Ks = [528 520]; Z = Zs(bg); K = Ks(bg);
    E = 2*K; P = 2*Z; N = (bg==1)*66*Z + (bg==2)*50*Z;
    H = nr_ldpc_pcm(bg,Z,E); alphas = [0 0.25 0.5 1];
    bits = int8(randi([0 1],K,32)); coded = nrLDPCEncode(bits,bg);
    v = 10^(-2/10); tx = double(coded(1:E,:));
    llr = 2*(1-2*tx+sqrt(v)*randn(E,32))/v;
    [soft,~,~] = nrLDPCDecode([llr;zeros(N-E,32)],bg,5,...
        'Algorithm','Normalized min-sum','ScalingFactor',0.75,...
        'Termination','early','DecisionType','soft','OutputFormat','whole');
    for f = 1:32
        words = mwbf_sweep_frame(soft(1:P+E,f),H,alphas);
        for a = 1:numel(alphas)
            for step = 1:2
                maxSteps = [2 8];
                actual = layered_nms_mwbf_decode(llr(:,f),bg,Z,5,...
                    maxSteps(step),0.75,alphas(a));
                column = 2+(a-1)*4+(step-1)*2;
                assert(isequal(actual,words(:,column)),...
                    'Mismatch BG%d frame %d alpha %g steps %d',bg,f,alphas(a),maxSteps(step))
            end
        end
    end
end
fprintf('MWBF sweep matches original for 512 paired cases.\n');
end
