%% CCRK: Contextual representation for ensemble clustering
% MATLAB R2016b+; Statistics and Machine Learning Toolbox.

clear;
clc;

%% Experimental settings
DATASET_NAME = 'ProteinTest_6621n_357d_3c_CDKM200.mat';
POOL_SIZE = 200;
m = 20;
NUM_RUNS = 10;
SAMPLE_MASTER_SEED = 20260813;
SEED = 1;
KMEANS_REPLICATES = 20;
KMEANS_MAXIT = 200;
MAX_REDUCED_BYTES = 512*2^20; % Estimated reduced workspace limit
THREAD_LIMIT = 1;

maxNumCompThreads(THREAD_LIMIT);

%% Load data and sample base partitions
scriptRoot = fileparts(mfilename('fullpath'));
addpath(fullfile(scriptRoot,'utils'));
matFile = fullfile(scriptRoot,'datasets',DATASET_NAME);
data = load(matFile,'BPs','Y');
assert(isfield(data,'BPs') && isfield(data,'Y'), ...
    'MAT file must contain BPs and Y.');
assert(isnumeric(data.Y) && isreal(data.Y) && isvector(data.Y) && ...
    numel(data.Y)>=3 && all(isfinite(data.Y(:))), ...
    'Y must be a finite real numeric vector with at least three samples.');
Y = double(data.Y(:));
assert(isnumeric(data.BPs) && isreal(data.BPs) && ismatrix(data.BPs), ...
    'BPs must be a real numeric matrix.');
E_pool = double(data.BPs);
clear data;
s = numel(Y);
if size(E_pool,1) ~= s
    E_pool = E_pool.';
end
poolSize = size(E_pool,2);
c = numel(unique(Y));
assert(isequal(size(E_pool),[s,POOL_SIZE]) && m >= 1 && m == floor(m) && m <= poolSize, ...
    'Expected an s-by-200 base-partition pool.');
assert(c >= 1 && c < s-1, 'Require 1 <= c < s-1.');

SampleSeed = SAMPLE_MASTER_SEED + (0:NUM_RUNS-1)';
selected = zeros(NUM_RUNS,m);
for r = 1:NUM_RUNS
    rng(SampleSeed(r),'twister');
    selected(r,:) = randperm(poolSize,m);
end
fprintf('CCRK | %s\ns=%d, c=%d, Pool=%d, m=%d, Runs=%d\n', ...
    DATASET_NAME,s,c,poolSize,m,NUM_RUNS);

%% Run experiments
metricNames = {'ACC','NMI','ARI','Build_s','Eigs_s','Kmeans_s','Total_s'};
values = zeros(NUM_RUNS,numel(metricNames));
for r = 1:NUM_RUNS
    E = E_pool(:,selected(r,:));
    [pred,times] = CCRK(E,c,SEED,KMEANS_REPLICATES, ...
        KMEANS_MAXIT,MAX_REDUCED_BYTES);
    contingency = ccrk_contingency_matrix(Y,pred);
    values(r,:) = [ccrk_compute_acc(contingency), ...
        ccrk_compute_nmi(contingency),ccrk_compute_ari(contingency),times];
    fprintf('Run %02d/%02d: ACC=%.6f, NMI=%.6f, ARI=%.6f, Time=%.4f s\n', ...
        r,NUM_RUNS,values(r,1),values(r,2),values(r,3),values(r,7));
end

%% Summarize and export results
means = mean(values,1);
stdev = std(values,0,1);
Results = table(repmat({DATASET_NAME},NUM_RUNS,1),repmat({'CCRK'},NUM_RUNS,1), ...
    (1:NUM_RUNS)',repmat(s,NUM_RUNS,1),repmat(poolSize,NUM_RUNS,1), ...
    repmat(m,NUM_RUNS,1),repmat(c,NUM_RUNS,1),SampleSeed,repmat(SEED,NUM_RUNS,1), ...
    'VariableNames',{'Dataset','Method','Run','N','PoolV','V','C','SampleSeed','Seed'});
Results = [Results,array2table(values,'VariableNames',metricNames)];
Summary = table({DATASET_NAME},{'CCRK'},s,poolSize,m,c,NUM_RUNS, ...
    'VariableNames',{'Dataset','Method','N','PoolV','V','C','Runs'});
for j = 1:numel(metricNames)
    Summary.([metricNames{j},'_mean']) = means(j);
    Summary.([metricNames{j},'_std']) = stdev(j);
end
Summary.Total_s_sum = sum(values(:,7));
SelectedBPs = [table((1:NUM_RUNS)',SampleSeed,'VariableNames',{'Run','SampleSeed'}), ...
    array2table(selected,'VariableNames',arrayfun(@(j) sprintf('BP_%02d',j), ...
    1:m,'UniformOutput',false))];
Setting = table( ...
    {'DatasetFile';'PoolSize';'EnsembleSize';'Runs';'SampleMasterSeed';'SolverSeed'; ...
     'KmeansReplicates';'KmeansMaxIter';'SpectralSolver';'MaxReducedBytes'; ...
     'ThreadLimit';'KmeansBackend';'MATLABVersion';'Computer';'Sampling'; ...
     'MetricScale';'Statistics';'Timing';'ScriptFile'}, ...
    {matFile;num2str(poolSize);num2str(m);num2str(NUM_RUNS);num2str(SAMPLE_MASTER_SEED);num2str(SEED); ...
     num2str(KMEANS_REPLICATES);num2str(KMEANS_MAXIT);'Exact reduced EVD (eig)';num2str(MAX_REDUCED_BYTES); ...
     num2str(maxNumCompThreads);'MATLAB kmeans';version;computer; ...
     'rng(SampleMasterSeed+Run-1,twister); randperm(poolSize,m)'; ...
     'ACC/NMI/ARI as fractions; time in seconds'; ...
     'Mean and sample standard deviation over all runs'; ...
     ['Total includes algorithm and runtime guards; excludes loading, sampling, evaluation and Excel output. ', ...
      'Eigs_s includes factorization, reduced matrix construction, EVD and lifting. Kmeans_s includes row normalization']; ...
     [mfilename('fullpath'),'.m']}, ...
    'VariableNames',{'Item','Value'});

resultDir = fullfile(scriptRoot,'results');
if ~exist(resultDir,'dir')
    mkdir(resultDir);
end
[~,datasetBase] = fileparts(DATASET_NAME);
[~,runID] = fileparts(tempname(resultDir));
excelFile = fullfile(resultDir,sprintf('CCRK_%s_%dBP_%druns_%s_%s.xlsx', ...
    datasetBase,m,NUM_RUNS,datestr(now,'yyyymmdd_HHMMSS'),runID));
writetable(Summary,excelFile,'Sheet','Summary');
writetable(Results,excelFile,'Sheet','Results');
writetable(SelectedBPs,excelFile,'Sheet','SelectedBPs');
writetable(Setting,excelFile,'Sheet','Setting');

fprintf('\nACC = %.6f +/- %.6f\n',means(1),stdev(1));
fprintf('NMI = %.6f +/- %.6f\n',means(2),stdev(2));
fprintf('ARI = %.6f +/- %.6f\n',means(3),stdev(3));
fprintf('Mean time = %.4f s\nResults: %s\n',means(7),excelFile);

