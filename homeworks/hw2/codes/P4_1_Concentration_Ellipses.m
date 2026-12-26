% System Identification HW2 -- Problem 4.1(e)
% Concentration ellipses of the two-parameter linear trend estimator.
% BOTH time-index conventions from part (a) are shown, for N = 3 and 8.
% The true parameter vector is not specified, so coordinates are deviations
% Delta theta = theta_hat - theta_true and all ellipses are centered at zero.
clear; clc; close all;

outDir = fullfile(pwd,'HW2_results');
if ~exist(outDir,'dir'), mkdir(outDir); end
logFile = fullfile(outDir,'P4_1_results.txt');
if exist(logFile,'file'), delete(logFile); end
diary(logFile);

lambda2 = 0.1;
zeta = 2;
Nvals = [3 8];
angle = linspace(0,2*pi,1001);
circle = [cos(angle); sin(angle)];
colors = [0.08 0.35 0.68; 0.83 0.27 0.12];

fprintf('Problem 4.1(e): lambda^2 = %.3f, zeta = %.2f\n',lambda2,zeta);
fprintf('Coordinates: Delta a and Delta b; center = (0,0).\n');
fprintf('Gaussian joint probability: %.8f\n\n',1-exp(-zeta/2));

f = figure('Color','w','Position',[100 100 1120 525]);
for mode = 1:2
    subplot(1,2,mode); hold on; grid on; box on;
    for k = 1:numel(Nvals)
        N = Nvals(k);
        if mode == 1
            t = (1:N)';
            caseName = 't = 1,...,N';
        else
            t = (-N:N)';
            caseName = 't = -N,...,N';
        end
        n = numel(t);
        Phi = [ones(n,1), t];
        M = Phi'*Phi;
        P = lambda2*(M\eye(2));
        P = (P+P')/2;
        % Verify independently using centered-time formulas.
        tbar = mean(t);
        Stt = sum((t-tbar).^2);
        Pformula = lambda2*[1/n+tbar^2/Stt, -tbar/Stt; -tbar/Stt, 1/Stt];
        assert(norm(P-Pformula,'fro') < 1e-11,'Covariance formulas disagree.');
        [V,D] = eig(P);
        [ev,ord] = sort(diag(D),'descend');
        V = V(:,ord);
        semiaxes = sqrt(zeta*ev);
        B = V*diag(semiaxes);
        ellipse = B*circle;
        level = sum(ellipse.*(P\ellipse),1);
        assert(max(abs(level-zeta)) < 1e-9,'Ellipse level check failed.');
        plot(ellipse(1,:),ellipse(2,:),'LineWidth',2.2,...
            'Color',colors(k,:),'DisplayName',sprintf('N = %d',N));
        rho = P(1,2)/sqrt(P(1,1)*P(2,2));
        orientation = mod(atan2d(V(2,1),V(1,1))+90,180)-90;
        fprintf('%s, N = %d, sample count = %d\n',caseName,N,n);
        fprintf('P = [%.10f  %.10f; %.10f  %.10f]\n',P(1,1),P(1,2),P(2,1),P(2,2));
        fprintf('rho = %.10f, semiaxes = [%.10f, %.10f]\n',rho,semiaxes(1),semiaxes(2));
        fprintf('Major-axis orientation (deg) = %.6f, ellipse check = %.3e\n\n',...
            orientation,max(abs(level-zeta)));
    end
    plot(0,0,'k+','MarkerSize',9,'LineWidth',1.3,'HandleVisibility','off');
    xlabel('\Delta a'); ylabel('\Delta b');
    title(caseName,'FontWeight','normal');
    legend('Location','best'); axis equal;
    set(gca,'FontSize',12);
end
save_png(f,fullfile(outDir,'P4_1_Concentration_Ellipses.png'));
diary off;
fprintf('Saved plot and text report in: %s\n',outDir);

function save_png(f,path)
    if exist('exportgraphics','file')
        exportgraphics(f,path,'Resolution',300);
    else
        print(f,path,'-dpng','-r300');
    end
end
