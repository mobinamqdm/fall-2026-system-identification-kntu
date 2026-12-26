% System Identification HW2 -- Problem 6.1
% Plot the analytically derived strict Schur-stability region of the AR(2)
% polynomial z^2 + a1*z + a2, and verify it by checking root magnitudes.
clear; clc; close all;
outDir = fullfile(pwd,'HW2_results');
if ~exist(outDir,'dir'), mkdir(outDir); end
logFile = fullfile(outDir,'P6_1_results.txt');
if exist(logFile,'file'), delete(logFile); end
diary(logFile);

% Open interior of the triangle (-2,1), (0,-1), (2,1).
vertices = [-2 1; 0 -1; 2 1];
f = figure('Color','w','Position',[100 100 850 640]);
hold on; grid on; box on;
patch(vertices(:,1),vertices(:,2),[0.24 0.61 0.77],...
    'FaceAlpha',0.24,'EdgeColor','none','DisplayName','Stable interior');
plot([-2 0],[1 -1],'--','Color',[0.15 0.36 0.64],...
    'LineWidth',2,'DisplayName','1+a_1+a_2=0');
plot([0 2],[-1 1],'--','Color',[0.76 0.28 0.15],...
    'LineWidth',2,'DisplayName','1-a_1+a_2=0');
plot([-2 2],[1 1],'--','Color',[0.20 0.52 0.23],...
    'LineWidth',2,'DisplayName','a_2=1');
plot(vertices(:,1),vertices(:,2),'ko','MarkerFaceColor','w',...
    'MarkerSize',7,'HandleVisibility','off');
plot(0,0,'k+','MarkerSize',9,'LineWidth',1.4,'HandleVisibility','off');
text(-2.06,1.1,'(-2,1)','FontSize',11,'HorizontalAlignment','center');
text(2.06,1.1,'(2,1)','FontSize',11,'HorizontalAlignment','center');
text(0,-1.13,'(0,-1)','FontSize',11,'HorizontalAlignment','center');
xlabel('a_1'); ylabel('a_2');
title('AR(2): asymptotically stable parameter region (boundaries excluded)');
axis([-2.55 2.55 -1.45 1.45]); axis equal;
legend('Location','southoutside','NumColumns',2);
set(gca,'FontSize',12);
save_png(f,fullfile(outDir,'P6_1_AR2_Stability.png'));

fprintf('Problem 6.1: stability iff 1+a1+a2>0, 1-a1+a2>0, 1-a2>0.\n');
fprintf('Boundary roots lie on the unit circle; boundary is not asymptotically stable.\n');
fprintf('%8s %8s %12s %s\n','a1','a2','max |root|','Classification');
points = [0 0; -1.2 0.5; 1.2 0.5; 0 -0.8; 0 1; ...
    -1.5 0.5; 1.5 0.5; 0 -1; 0 1.2; 1.5 0.1; -2.1 1];
tol = 1e-10;
for i = 1:size(points,1)
    a1 = points(i,1); a2 = points(i,2);
    r = roots([1 a1 a2]);
    rho = max(abs(r));
    if rho < 1-tol
        classification = 'Stable';
    elseif rho > 1+tol
        classification = 'Unstable';
    else
        classification = 'Unit-circle root (not asymptotically stable)';
    end
    fprintf('%8.3f %8.3f %12.8f %s\n',a1,a2,rho,classification);
end

% Independent dense-grid verification with analytic quadratic roots.
[A1,A2] = meshgrid(linspace(-2.5,2.5,251),linspace(-1.4,1.4,181));
disc = sqrt(complex(A1.^2-4*A2));
z1 = (-A1+disc)/2;
z2 = (-A1-disc)/2;
rho = max(abs(z1),abs(z2));
jury1 = 1+A1+A2;
jury2 = 1-A1+A2;
jury3 = 1-A2;
theory = jury1>0 & jury2>0 & jury3>0;
byRoots = rho<1;
% Exclude points numerically on a stability boundary.
marg = min(min(abs(jury1),abs(jury2)),abs(jury3));
away = marg>1e-8 & abs(rho-1)>1e-8;
numMismatch = nnz((theory~=byRoots) & away);
fprintf('\nGrid points checked away from boundaries: %d\n',nnz(away));
fprintf('Disagreements between inequalities and roots: %d\n',numMismatch);
assert(numMismatch==0,'Stability verification failed.');
diary off;
fprintf('Saved plot and text report in: %s\n',outDir);

function save_png(f,path)
    if exist('exportgraphics','file')
        exportgraphics(f,path,'Resolution',300);
    else
        print(f,path,'-dpng','-r300');
    end
end
