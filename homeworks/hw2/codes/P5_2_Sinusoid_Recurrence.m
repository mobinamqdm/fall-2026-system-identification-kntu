% System Identification HW2 -- Problem 5.2
% Direct vectorized sine, direct scalar sine loop, and two-term recurrence.
% Base MATLAB only. Timing is machine-dependent and should be reported from
% the actual run. The directly evaluated double-precision sine is a reference,
% not exact arithmetic. Compare timings and numerical differences separately.
clear; clc; close all;
outDir = fullfile(pwd,'HW2_results');
if ~exist(outDir,'dir'), mkdir(outDir); end
logFile = fullfile(outDir,'P5_2_results.txt');
if exist(logFile,'file'), delete(logFile); end
diary(logFile);

A = 1.5;
phase = 0.4;
omega = 0.37;
Ns = [1000 10000 100000 1000000];
times = zeros(numel(Ns),3);
fprintf('Problem 5.2 | amplitude = %.3f, phase = %.3f rad\n',A,phase);
fprintf('Benchmark omega = %.6f rad/sample\n',omega);
fprintf('MATLAB version: %s\n',version);
fprintf('Timing using timeit, in seconds; allocation included.\n\n');
fprintf('%10s %14s %14s %14s %14s %14s\n','N','vector sin','loop sin','recurrence','loop/rec','vector/rec');
for i = 1:numel(Ns)
    N = Ns(i);
    f1 = @() sinusoid_vector(N,A,omega,phase);
    f2 = @() sinusoid_loop(N,A,omega,phase);
    f3 = @() sinusoid_recur(N,A,omega,phase);
    % Warm up all code paths before measurement.
    f1(); f2(); f3();
    times(i,:) = [timeit(f1),timeit(f2),timeit(f3)];
    fprintf('%10d %14.7g %14.7g %14.7g %14.5f %14.5f\n',...
        N,times(i,1),times(i,2),times(i,3),times(i,2)/times(i,3),times(i,1)/times(i,3));
end
fprintf('\nA ratio > 1 means recurrence was faster than the compared method.\n');

f = figure('Color','w','Position',[100 100 900 530]);
loglog(Ns,times(:,1),'-o','LineWidth',2,'MarkerSize',7); hold on;
loglog(Ns,times(:,2),'-s','LineWidth',2,'MarkerSize',7);
loglog(Ns,times(:,3),'-d','LineWidth',2,'MarkerSize',7);
grid on; box on; xlabel('Number of samples N'); ylabel('Runtime (s)');
legend('Vectorized direct sin','Scalar direct sin loop','Recurrence','Location','best');
title('Measured runtime (same amplitude, frequency and phase)');
set(gca,'FontSize',12);
save_png(f,fullfile(outDir,'P5_2_Runtime.png'));

% Accuracy test at a typical frequency and near 0 and pi.
% The recurrence is marginally stable: no internal damping of roundoff.
Nerr = 1000000;
omegas = [0.001, 0.37, pi-0.001];
sampleIndex = unique(round(logspace(0,log10(Nerr),1600)));
sampleIndex(sampleIndex < 1 | sampleIndex > Nerr) = [];
fprintf('\nAccuracy test N = %d (reference: double-precision direct sin)\n',Nerr);
fprintf('%14s %15s %15s %15s %15s\n','omega','max abs error','RMS error','last abs error','max residual');
f2 = figure('Color','w','Position',[100 100 1100 480]);
subplot(1,2,1); hold on; grid on; box on; set(gca,'XScale','log','YScale','log');
subplot(1,2,2); hold on; grid on; box on; set(gca,'XScale','log','YScale','log');
for i = 1:numel(omegas)
    w = omegas(i);
    uDirect = sinusoid_vector(Nerr,A,w,phase);
    uRec = sinusoid_recur(Nerr,A,w,phase);
    err = uRec-uDirect;
    envelope = cummax(abs(err));
    residual = uRec(3:end)-2*cos(w)*uRec(2:end-1)+uRec(1:end-2);
    fprintf('%14.8f %15.7e %15.7e %15.7e %15.7e\n',...
        w,max(abs(err)),sqrt(mean(err.^2)),abs(err(end)),max(abs(residual)));
    subplot(1,2,1);
    loglog(sampleIndex,max(abs(err(sampleIndex)),eps(A)),...
        'LineWidth',1.1,'DisplayName',sprintf('omega = %.5g',w));
    subplot(1,2,2);
    loglog(sampleIndex,max(envelope(sampleIndex),eps(A)),...
        'LineWidth',1.8,'DisplayName',sprintf('omega = %.5g',w));
end
subplot(1,2,1); xlabel('Sample index'); ylabel('|u_{rec}-u_{direct}|');
title('Absolute difference'); legend('Location','best'); set(gca,'FontSize',11);
subplot(1,2,2); xlabel('Sample index'); ylabel('Running maximum absolute difference');
title('Accumulation envelope'); legend('Location','best'); set(gca,'FontSize',11);
save_png(f2,fullfile(outDir,'P5_2_Error.png'));
diary off;
fprintf('Saved plots and text report in: %s\n',outDir);

% Three generators use the exact same time convention t = 1,...,N.
function u = sinusoid_vector(N,A,w,p)
    t = (1:N)';
    u = A*sin(w*t+p);
end
function u = sinusoid_loop(N,A,w,p)
    u = zeros(N,1);
    for t = 1:N
        u(t) = A*sin(w*t+p);
    end
end
function u = sinusoid_recur(N,A,w,p)
    u = zeros(N,1);
    if N == 0, return; end
    u(1) = A*sin(w+p);
    if N == 1, return; end
    u(2) = A*sin(2*w+p);
    c = 2*cos(w);
    for t = 3:N
        u(t) = c*u(t-1)-u(t-2);
    end
end
function save_png(f,path)
    if exist('exportgraphics','file')
        exportgraphics(f,path,'Resolution',300);
    else
        print(f,path,'-dpng','-r300');
    end
end
