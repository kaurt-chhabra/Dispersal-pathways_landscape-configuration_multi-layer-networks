function figS4(dataDir,figDir)
% Fig. S1.4: state of the landscape over (W, D). Fill colour: state after
% restoration. Stripes: state after degradation, where the two differ.
suppDir = fileparts(mfilename('fullpath'));
root = fileparts(suppDir);
addpath(fullfile(root,'functions'))
if nargin < 1, dataDir = fullfile(suppDir,'data'); end
if nargin < 2, figDir  = fullfile(suppDir,'figures'); end
load(fullfile(root,'data','common.mat'),'par')
load(fullfile(dataDir,'commonS.mat'),'sup')
load(fullfile(dataDir,'figS4_data.mat'),'W','epsv','Dv','xh','Xu','Xdeg','Xres')

% states: 1 collapsed, 2 vegetated, 3 partial
col = [47 62 87; 228 87 46; 244 227 178]/255;
Wiso = [par.r*par.H, par.r*(par.H + (par.K-par.H)^2/(4*par.K))];

% pixel grid of one panel and the cell (W, D) each pixel belongs to
nx = 750;
ny = 570;
[px,py] = meshgrid((0.5:nx)/nx,(0.5:ny)/ny);
Wpix = W(1) + px(1,:)*(W(end)-W(1));
Dpix = py(:,1)';
[~,iw] = min(abs(Wpix' - W),[],2);
[~,id] = min(abs(Dpix' - Dv),[],2);
stripe = mod(px*nx - py*ny,33) < 11;          % diagonal stripes

fig = new_figure(1440,900);
letters = 'ABCDEFGHI';
for it = 1:3
    for ie = 1:3
        Sres = modal_state(sup.S4,Xres(:,it,ie,:,:),Xu(:,it,ie,:,:),xh);   % D x W
        Sdeg = modal_state(sup.S4,Xdeg(:,it,ie,:,:),Xu(:,it,ie,:,:),xh);

        A = Sres(id,iw);
        B = Sdeg(id,iw);
        A(stripe) = B(stripe);
        img = reshape(col(A(:),:),ny,nx,3);

        ax = axes(fig,'Position',[0.12+(ie-1)*0.29, 0.70-(it-1)*0.27, 0.26, 0.22]);
        image(ax,[Wpix(1) Wpix(end)],[Dpix(1) Dpix(end)],img)
        hold(ax,'on')
        for k = 1:2
            plot(ax,[Wiso(k) Wiso(k)],[0 1],'k:','LineWidth',1.5)
        end
        set(ax,'YDir','normal','Layer','top','XTick',50:2:56,'YTick',0:0.25:1)
        xlim(ax,[W(1) W(end)])
        ylim(ax,[0 1])
        if it < 3, set(ax,'XTickLabel',[]), else, xlabel(ax,'Stress $W$'), end
        if ie > 1
            set(ax,'YTickLabel',[])
        else
            ylabel(ax,'$D$')
            text(ax,-0.28,0.5,par.topoName{it},'Units','normalized','Rotation',90, ...
                'HorizontalAlignment','center')
        end
        if it == 1
            text(ax,0.5,1.13,sprintf('$\\epsilon = %.3g$',epsv(ie)),'Units','normalized', ...
                'HorizontalAlignment','center')
        end
        panel_letter(ax,letters(3*(it-1)+ie))
    end
end

% legend
key = axes(fig,'Position',[0.12 0.025 0.84 0.04],'Visible','off');
hold(key,'on')
[sx,sy] = meshgrid(1:60,1:40);
label = {'Fully collapsed','Fully vegetated','Partial','Bistable'};
x = [0.04 0.29 0.54 0.75];
for k = 1:4
    if k < 4
        A = k*ones(size(sx));
    else
        A = ones(size(sx));
        A(mod(sx-sy,20) < 7) = 2;
    end
    image(key,[x(k) x(k)+0.03],[0.25 0.75],reshape(col(A(:),:),40,60,3))
    rectangle(key,'Position',[x(k)-0.0003 0.23 0.0306 0.54],'LineWidth',1)
    text(key,x(k)+0.04,0.5,label{k},'VerticalAlignment','middle')
end
xlim(key,[0 1])
ylim(key,[0 1])

save_figure(fig,figDir,'FigS4')
end

function S = modal_state(s,X,Xu,xh)
% classify each network, then take the most frequent state (D x W)
nR = size(X,1);
nD = size(X,4);
nW = size(X,5);
X = reshape(X,nR,nD,nW);
ref = reshape(Xu,nR,nD,nW);
iso = repmat(reshape(xh,1,1,nW),nR,nD,1);

state = 3*ones(size(X));
state(X > s.fullFrac*ref) = 2;
state(X < s.emptyFrac*ref) = 1;
lost = ref < s.emptyFrac*iso;           % no vegetated state without perturbation
state(lost) = 3;
state(lost & X < s.emptyFrac*iso) = 1;

n = cat(3,squeeze(sum(state == 1,1)),squeeze(sum(state == 2,1)),squeeze(sum(state == 3,1)));
[~,S] = max(n,[],3);                    % ties: collapsed, then vegetated
end
