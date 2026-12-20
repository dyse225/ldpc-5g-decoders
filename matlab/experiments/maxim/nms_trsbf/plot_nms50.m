function plot_nms50
out=fullfile(fileparts(mfilename('fullpath')),'results');
A=load(fullfile(out,'thresholds.mat'));
B=load(fullfile(out,'limits.mat'));
assert(isequal(B.T(1,:),A.selected))
for name=["thresholds" "limits"]
    if name=="thresholds", S=A; x=S.T(:,1); label='Порог T'; else
        S=B;x=S.caps(:,1); label='Максимальное число итераций TRSBF';
    end
    N=sum([S.points.N]);
    f=canvas(2);
    for j=1:2
        nexttile;hold on
        if j==1, y=100*S.bit/(520*N); else, y=100*S.frame/N;end
        idx=1:numel(x);
        if name=="thresholds" && j==1
            idx=2:numel(x);
            title(sprintf('T = 1     nms %.4f %%     channel %.4f %%',y(2,:)),'FontWeight','normal');
        end
        p=1:numel(idx);
        curves(p,[repmat(y(1,1),numel(idx),1) y(idx+1,:)],j);
        xticks(p);xticklabels(string(x(idx))); xlim([.8 p(end)+.2])
        for m=1:2
            q=find(x(idx)==S.selected(m));
            if ~isempty(q) && j==1
                plot(q,y(idx(q)+1,m),'ko','MarkerSize',17,'LineWidth',1.3,'HandleVisibility','off')
            end
        end
        if j==2,xlabel(label);end
        if all(y(:)==y(1)), ylim(y(1)+[-.01 .01]);end
    end
    finish(f,out,name)
end
if ~isfile(fullfile(out,'comparison.mat')),return;end
C=load(fullfile(out,'comparison.mat'));P=C.points;
assert(isequal([P.db],1:.25:2.5))
for F=P
    assert(isequal(F.caps,B.selected) && isequal(F.T,A.selected))
    assert(isequal(F.frame,F.frame(1,:)-F.fixed+F.lost))
    assert(isequal(F.ber,F.bit/(520*F.N)) && isequal(F.fer,F.frame/F.N))
    fprintf('%g N=%d errors=%d %d %d bits=%d %d %d fixed=%d %d lost=%d %d\n',F.db,F.N,F.frame(1),F.frame(2,:),F.bit(1),F.bit(2,:),F.fixed(2,:),F.lost(2,:))
end
f=canvas(3);x=[P.db];
for j=1:2
    nexttile;hold on;set(gca,'YScale','log');
    if j==1,y=cat(3,P.ber);else,y=cat(3,P.fer);end
    curves(x,reshape(y([1 2 4]+(0:4:4*numel(x)-1)'),[],3),j);
    xticks(x);xlim([.95 2.55]);
end
nexttile; hold on
a=cat(3,P.bit);D=squeeze(a(1,:,:)-a(2,:,:))';
h=bar(x,D,'grouped');h(1).FaceColor=[0 .39 .74];h(2).FaceColor=[.87 .33 .05];
grid on;xticks(x);ylabel({'На сколько меньше';'битовых ошибок'});xlabel('E_b/N_0, дБ');
legend('nms','channel','Location','northeast','Orientation','horizontal');
finish(f,out,'comparison')
end

function f=canvas(n)
f=figure('Visible','off','Color','white','Theme','light','Position',[40 40 1220 760]);
set(f,'DefaultAxesFontSize',15,'DefaultAxesFontName','Arial')
tiledlayout(n,1,'Padding','compact','TileSpacing','compact')
end
function curves(x,y,j)
plot(x,y(:,1),'k--s','LineWidth',1.6,'MarkerSize',13);
plot(x,y(:,2),'-o','Color',[0 .39 .74],'LineWidth',2,'MarkerSize',9);
plot(x,y(:,3),':x','Color',[.87 .33 .05],'LineWidth',2.2,'MarkerSize',8);
grid on;box on
lab=["BER" "FER"];
if strcmp(get(gca,'YScale'),'linear'),ylabel(lab(j)+", %");else,ylabel(lab(j));end
if j==1,legend('NMS (50)','NMS + TRSBF (nms)','NMS + TRSBF (channel)','Location','northoutside','Orientation','horizontal');end
end
function finish(f,out,name)
exportgraphics(f,fullfile(out,name+".png"),'Resolution',160,'Padding',12);close(f)
end
