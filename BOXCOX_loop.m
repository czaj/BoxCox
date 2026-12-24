function [Results, LL] = BOXCOX_loop(INPUT, EstimOpt, k)
% BOXCOX_LOOP  Estimates the model of BOXCOX k times from different starting values.
%
%   [Results,LL] = BOXCOX_loop(INPUT,EstimOpt,k)
%
% The first run has the starting values of BOXCOX (EstimOpt.b0 if given). The others have
% these values multiplied by random factors between 0.3 and 1.8, so that a starting value of
% 0 (the default for exponential transformation parameters) is 0 in every run. Results is
% the run with the highest log-likelihood, LL holds the k log-likelihoods (NaN for a run that
% stopped with an error, for example an overflow at its starting values). Call rng first to
% make the factors repeatable. INPUT and EstimOpt are described in BOXCOX and README.md.

if k < 1
    k = 1;
end

OutputFile = [];
if k > 1 && isfield(EstimOpt,'OutputFile') % the results file is written once, for the run that is returned (below)
    OutputFile = EstimOpt.OutputFile;
    EstimOpt.OutputFile = [];
end

Results_loop = cell(k,1);
disp([num2str(1,'%1.0f'), '/', num2str(k, '%1.0f'), ' Box-Cox models'])

Results_loop{1} = BOXCOX(INPUT,EstimOpt);
LL = zeros(k,1);
LL(1) = Results_loop{1}.LL;
if k > 1
    b0 = Results_loop{1}.b0_old;
    for i = 2:k
        EstimOpt.b0 = b0.*unifrnd(0.3,1.8, length(b0),1);
        disp([num2str(i,'%1.0f'), '/', num2str(k, '%1.0f'), ' Box-Cox models'])
        try
            Results_loop{i} = BOXCOX(INPUT,EstimOpt);
            LL(i) = Results_loop{i}.LL;
        catch problem % the model cannot be estimated from these starting values: the other runs count
            cprintf(rgb('DarkOrange'), 'WARNING: Run %d of %d stopped: %s\n', i, k, strrep(problem.message,newline,' '))
            LL(i) = NaN;
        end
    end
    ind = find(LL == max(LL));
    Results = Results_loop{ind};
    if ~isempty(OutputFile) % the returned run once more, from its own starting values: the file holds what is returned
        disp(['Best of ', num2str(k, '%1.0f'), ' Box-Cox models again, with the results file'])
        EstimOpt.b0 = Results.b0_old;
        EstimOpt.OutputFile = OutputFile;
        Results = BOXCOX(INPUT,EstimOpt);
    end
else
    Results = Results_loop{1};
end
    