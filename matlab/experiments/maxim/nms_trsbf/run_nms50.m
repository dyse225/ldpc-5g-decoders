function run_nms50(stage)
% stage 1: thresholds, 2: limits, 3: independent test.
here=fileparts(mfilename('fullpath'));
addpath(fullfile(here,'../../..'),fullfile(here,'../../matvey'));
out=fullfile(here,'results'); if ~isfolder(out),mkdir(out);end
H=nr_ldpc_pcm(2,52,1040);
modes=["nms","channel"];
if stage==1
    db=[1 1.25 1.5]; T=repmat((1:9)',1,2); caps=300*ones(size(T));
elseif stage==2
    db=[1 1.25 1.5]; a=load(fullfile(out,'thresholds.mat'),'selected');
    T=repmat(a.selected,4,1);caps=repmat([10;50;100;300],1,2);
else
    assert(stage==3); db=1:.25:2.5;
    a=load(fullfile(out,'limits.mat'),'selected','T');T=a.T(1,:);caps=a.selected;
end
ids=1:numel(db);

for d=ids
    F=struct('db',db(d),'N',0,'seed',9200+100*stage+d,'alpha',.7,'limit',50,'T',T,'caps',caps);
    maxN=2048;target=inf;
    if stage==3, maxN=1e6;target=100;end
    rng(F.seed,'twister');
    for field=["bit","frame","fixed","lost","steps"]
        F.(field)=zeros(size(T,1)+1,2);
    end
    F.nms=0; v=10^(-db(d)/10);
    while F.N<maxN && min(F.frame,[],'all')<target
        b=min(128,maxN-F.N);
        u=randi([0 1],520,b,'int8');
        cw=nrLDPCEncode(u,2);
        L=2*(1-2*double(cw(1:1040,:))+sqrt(v)*randn(1040,b))/v;
        [s,n]=nrLDPCDecode([L;zeros(1560,b)],2,50,'Algorithm','Normalized min-sum',...
            'ScalingFactor',.70,'OutputFormat','whole','DecisionType','soft','Termination','early');
        soft=s(1:size(H,2),:); z=soft<0;
        active=find(any(mod(H*double(z),2),1));
        x0=int8(z(1:520,:));ref=sum(x0~=u,1);
        F.nms=F.nms+sum(n);
        F.bit(1,:)=F.bit(1,:)+sum(ref); F.frame(1,:)=F.frame(1,:)+nnz(ref);
        for m=1:2
            if m==1, metric=soft; else, metric=[zeros(104,b);L]; end
            for k=1:size(T,1)
                x=x0;t=zeros(1,b);
                if ~isempty(active)
                    [xx,tt]=ldpc_trsbf_decode(metric(:,active),H,520,caps(k,m),T(k,m),z(:,active));
                    x(:,active)=xx;t(active)=tt;
                end
                if F.N==0 && k==1
                    [xx,nn,tt]=ldpc_nms_trsbf_decode(L(:,1:12),2,52,50,caps(k,m),T(k,m),.7,MetricSource=modes(m));
                    assert(isequal(xx,x(:,1:12)) && isequal(nn,n(1:12)) && isequal(tt,t(1:12)));
                end
                e=sum(u~=x,1);i=k+1;
                F.bit(i,m)=F.bit(i,m)+sum(e);
                F.frame(i,m)=F.frame(i,m)+nnz(e);
                F.fixed(i,m)=F.fixed(i,m)+nnz(ref>0 & e==0);
                F.lost(i,m)=F.lost(i,m)+nnz(ref==0 & e>0);
                F.steps(i,m)=F.steps(i,m)+sum(t);
            end
        end
        F.N=F.N+b;
        if mod(F.N,16384)==0,fprintf('%g %d\n',F.db,F.N);end
    end
    assert(isequal(F.frame,F.frame(1,:)-F.fixed+F.lost));
    F.ber=F.bit/(520*F.N);F.fer=F.frame/F.N;
    fprintf('DONE %g %d\n',F.db,F.N);disp([F.frame F.bit]);
    points(d)=F;
end
if stage<3
    frame=sum(cat(3,points.frame),3);bit=sum(cat(3,points.bit),3);
    for m=1:2
        [~,ix]=sortrows([frame(2:end,m) bit(2:end,m) caps(:,m) T(:,m)]);
        if stage==1, selected(m)=T(ix(1),m);else,selected(m)=caps(ix(1),m);end
    end
    names={'thresholds.mat','limits.mat'};
    save(fullfile(out,names{stage}),'points','selected','T','caps','frame','bit','modes');
    disp([frame bit]);disp(selected);
else
    save(fullfile(out,'comparison.mat'),'points','T','caps','modes');
end
end
