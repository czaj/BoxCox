function test_boxcox
% TEST_BOXCOX  Self-contained checks of BOXCOX on synthetic data (fixed seed, about 20 s).
%
% The package is compared with an independent computation of the likelihood (refNLL below,
% written from the model definition with normpdf) and with finite differences of it:
% log-likelihood, gradient returned with GradObj = 'on', BHHH and observed-Hessian standard
% errors, recovery of the true parameters, the limit lambda = 0, the maximum in models where
% fminunc stops before it, the results file, and the error messages.

rng(20261224,'twister');
n = 1500;
X = [ones(n,1), 1 + 2*rand(n,1), 1 + 3*rand(n,1)];
Z = 1.5 + 1.5*rand(n,1);
e = randn(n,1);
beta = [4; 1; 0.5];
bc = @(x,l) (x.^l - 1)/l;
quiet = struct('Diagnostics','off');

%% 1. Box-Cox on Y and on one regressor, two parameters
T = X; T(:,2) = bc(X(:,2),-0.5);
IN = struct('Y',(1 + 0.4*(T*beta + e)).^(1/0.4),'Xa',X);
TS = [1 NaN 2 NaN]; truth = [beta; 0.4; -0.5; 0];
E = quiet; E.TransStruct = TS;
[txt3,R3] = evalc('BOXCOX(IN,E)');                     % default: HessEstFix = 3, inverse of the observed Hessian
E.HessEstFix = 1; [txt1,R1] = evalc('BOXCOX(IN,E)');   % BHHH
nll = @(b) refNLL(IN.Y,IN.Xa,zeros(n,0),TS,b);
assert(abs(R1.LL + sum(nll(R1.bhat))) < 1e-8*abs(R1.LL),'1: log-likelihood differs from the direct computation');
[seB,seH] = refSE(nll,R1.bhat);
assert(max(abs(R1.std./seB - 1)) < 1e-4,'1: BHHH standard errors');
assert(max(abs(R3.std./seH - 1)) < 1e-3 && R3.EstimOpt.HessEstFix == 3,'1: observed-Hessian standard errors, the default');
assert(isequal(R1.bhat,R3.bhat) && isequal(R1.LL,R3.LL),'1: the estimates do not depend on HessEstFix');
assert(contains(txt3,'Covariance matrix: inverse of the numerical (observed) Hessian') && contains(txt1,'Covariance matrix: BHHH'),'1: the output names the covariance matrix');
assert(all(abs(R3.bhat - truth) < 4*R3.std),'1: true parameters not recovered within 4 standard errors');
assert(isequal(size(R1.R_out),[10 11]) && strcmp(R1.R_out{4,6},'Lambda0') && strcmp(R1.R_out{6,6},'Lambda1'),'1: layout of Results.R_out');
assert(abs(R1.stats(2) - R1.LL) < 1e-12 && R1.stats(5) == n && R1.stats(6) == 6,'1: Results.stats');
E = quiet; E.TransStruct = TS; E.MaxIter = 2; E.NamesY = 'price'; E.NamesA = ["const";"x2";"x3"];
Rn = estimate(IN,E);                              % names as a character vector and as a string array
assert(isequal(Rn.R_out(4:7,1),{'price';'const';'x2';'x3'}),'1: names given as char or string');
assert(R1.gain < 1e-3 && Rn.exitf == 0 && Rn.output.iterations <= 2 && Rn.gain > 1e-3,'1: Results.gain at the maximum and after two iterations');

%% 2. one Box-Cox parameter shared by Y and both regressors
T = X; T(:,2) = bc(X(:,2),0.5); T(:,3) = bc(X(:,3),0.5);
IN = struct('Y',(1 + 0.5*(T*beta + 0.5*e)).^(1/0.5),'Xa',X);
TS = [1 NaN 1 1]; truth = [beta; 0.5; log(0.5)];
E = quiet; E.TransStruct = TS;
R3 = estimate(IN,E);
E.HessEstFix = 1; R1 = estimate(IN,E);
E.HessEstFix = 2; R2 = estimate(IN,E);
nll = @(b) refNLL(IN.Y,IN.Xa,zeros(n,0),TS,b);
assert(abs(R1.LL + sum(nll(R1.bhat))) < 1e-8*abs(R1.LL),'2: log-likelihood');
[seB,seH] = refSE(nll,R1.bhat);
assert(max(abs(R1.std./seB - 1)) < 1e-4,'2: BHHH standard errors with a shared parameter (HessEstFix = 1)');
assert(max(abs(R2.std./seB - 1)) < 1e-4,'2: BHHH standard errors with a shared parameter (HessEstFix = 2)');
assert(max(abs(R3.std./seH - 1)) < 1e-3,'2: observed-Hessian standard errors with a shared parameter');
assert(all(abs(R3.bhat - truth) < 4*R3.std),'2: parameter recovery');
b = R1.bhat.*(1 + 0.05*sin(1:numel(R1.bhat))');   % gradient away from the optimum
for fd = {'forward','central'}
    [f,g] = LL_boxcox_MATlike(IN.Y,IN.Xa,zeros(n,0),R1.EstimOpt,struct('GradObj','on','Hessian','off','FinDiffType',fd{1}),b);
    gr = refGrad(nll,b);
    assert(abs(f - sum(nll(b))) < 1e-8*abs(f),'2: function value');
    assert(max(abs(g - gr)./max(1,abs(gr))) < 1e-5,['2: gradient with a shared parameter, ' fd{1} ' differences']);
    [~,gu,hu] = LL_boxcox_MATlike(IN.Y,IN.Xa,zeros(n,0),R1.EstimOpt,struct('GradObj','on','Hessian','user-supplied','FinDiffType',fd{1}),b);
    assert(isequal(gu,g),['2: gradient with a user-supplied Hessian, ' fd{1} ' differences']);   % the same derivatives in both branches
    assert(isequal(size(hu),[numel(b) numel(b)]) && all(eig((hu + hu')/2) > 0),'2: BHHH matrix returned as the Hessian');
    gfd.(fd{1}) = g;
end
assert(~isequal(gfd.forward,gfd.central),'2: forward and central differences give different gradients');

%% 3. exponential transformation with one parameter for Y and both regressors
T = X; T(:,2) = exp(0.3*X(:,2)); T(:,3) = exp(0.3*X(:,3));
IN = struct('Y',log(T*[3;2;0.5] + 0.5*e)/0.3,'Xa',X);
TS = [-1 NaN -1 -1]; truth = [3;2;0.5; log(0.3); log(0.5)];
E = quiet; E.TransStruct = TS; E.b0 = truth; E.HessEstFix = 3;
R3 = estimate(IN,E);
nll = @(b) refNLL(IN.Y,IN.Xa,zeros(n,0),TS,b);
assert(abs(R3.LL + sum(nll(R3.bhat))) < 1e-8*abs(R3.LL),'3: log-likelihood');
[~,seH] = refSE(nll,R3.bhat);                      % 1% too small here: the estimates are 2e-4 standard errors from the maximum, see BOXCOX (observed_hessian)
se = profileSE(@(p) olsLL(exp(exp(p)*IN.Y),[X(:,1) exp(exp(p)*X(:,2:3))]) + n*p + exp(p)*sum(IN.Y),R3.bhat(4),R3.std(4));
assert(abs(R3.std(4)/se - 1) < 2e-3 && max(abs(R3.std./seH - 1)) < 0.02,'3: observed-Hessian standard errors');
assert(all(abs(R3.bhat - truth) < 4*R3.std),'3: parameter recovery');
assert(max(abs(R3.DetailsTS([1 3 4],1) - exp(exp(R3.bhat(4))))) < 1e-12,'3: reported Theta is the base exp(alpha)');

%% 4. linear model with the default (exponential) variance function, default starting values
IN = struct('Y',X*beta + 0.5*exp(0.4*Z).*e,'Xa',X,'Xh',Z);
R1 = estimate(IN,setfield(quiet,'HessEstFix',1)); %#ok<SFLD> no TransStruct: no transformation, exp. variance function
TS = [NaN NaN NaN NaN -1]; truth = [beta; 0.4; log(0.5)];
assert(isequaln(R1.EstimOpt.TransStruct,TS),'4: default TransStruct');
assert(R1.b0_old(end-1) == 0,'4: exponential variance parameters start at 0');
nll = @(b) refNLL(IN.Y,IN.Xa,IN.Xh,TS,b);
assert(abs(R1.LL + sum(nll(R1.bhat))) < 1e-8*abs(R1.LL),'4: log-likelihood');
seB = refSE(nll,R1.bhat);
assert(max(abs(R1.std./seB - 1)) < 1e-4,'4: BHHH standard errors');
assert(all(abs(R1.bhat - truth) < 4*R1.std),'4: parameter recovery');

%% 5. lambda of Y fixed at 0 (TransActive / NotActive) is the log-linear model
IN = struct('Y',exp(0.2*(X*beta + e)),'Xa',X);
E = quiet; E.TransStruct = [1 NaN NaN NaN]; E.TransActive = [0 0 0 0]; E.NotActive = 0;
R1 = estimate(IN,E);
[bols,~,~,~,st] = regress(log(IN.Y),X);
assert(max(abs(R1.bhat(1:3) - bols)) < 1e-4,'5: coefficients equal OLS of log(Y)');
assert(R1.bhat(4) == 0 && isnan(R1.std(4)),'5: fixed parameter reported with its value and no standard error');
assert(isequal(sqrt(diag(R1.ihess)),R1.std(~isnan(R1.std))),'5: Results.ihess has the estimated parameters only, in the order of Results.bhat');
s2 = st(4)*(n-3)/n;                               % ML variance
assert(abs(R1.LL - (-n/2*(log(2*pi*s2) + 1) - sum(log(IN.Y)))) < 1e-4,'5: log-likelihood of the log-linear model');
E.NotActive = 1e-12;                              % abs(lambda) equal to EstimOpt.EPS: the power formula, next to the logarithm
R2 = estimate(IN,E);                              % (Y.^lambda - 1)/lambda is accurate to about 1e-4 there, the log-likelihood to about 1e-2
assert(abs(R2.LL - R1.LL) < 0.1 && max(abs(R2.bhat(1:3) - bols)) < 1e-3,'5: lambda fixed at EstimOpt.EPS');

%% 6. error messages
IN = struct('Y',X*beta + e,'Xa',X); IN.Y(3) = -1;
msg = failure(IN,struct('TransStruct',[1 NaN NaN NaN]));
assert(contains(msg,'strictly greater than zero'),'6: non-positive Y with a Box-Cox transformation');
IN.Y = abs(IN.Y) + 1;
[~,id] = failure(IN,struct('TransStruct',[1 NaN NaN NaN],'TransActive',[0 0 0 0]));
assert(strcmp(id,'BOXCOX:NotActive'),'6: TransActive without NotActive');
msg = failure(IN,struct('TransStruct',[1 NaN]));
assert(contains(msg,'Incorrect length of transformation parameter indicators'),'6: TransStruct of wrong length');
[~,id] = failure(IN,struct('TransStruct',[1 NaN NaN NaN],'HessEstFix',4));
assert(strcmp(id,'BOXCOX:HessEstFix'),'6: HessEstFix other than 0, 1, 2, 3');
id = '';
try
    evalc('BOXCOX(IN,[],struct())');              % the order of the DCE models: INPUT,Results_old,EstimOpt
catch problem
    id = problem.identifier;
end
assert(strcmp(id,'BOXCOX:inputs'),'6: three inputs');
kept = path; putBack = onCleanup(@() path(kept));  % Tools without its subfolder DERIVESTsuite, and not at all: said before the estimation
rmpath(fileparts(which('jacobianest')));
[~,id] = failure(IN,struct('TransStruct',[1 NaN NaN NaN],'Diagnostics','off'));
R1 = estimate(IN,struct('TransStruct',[1 NaN NaN NaN],'Diagnostics','off','HessEstFix',1));
rmpath(fileparts(which('outputf')));
[~,id1] = failure(IN,struct('HessEstFix',1));
clear putBack
assert(strcmp(id,'BOXCOX:Tools') && all(R1.std > 0) && strcmp(id1,'BOXCOX:Tools'),'6: Tools not on the path, or without its subfolders');

%% 7. optional results file
tdir = tempname; mkdir(tdir);                      % the files of this test, removed at the end
here = pwd; dState = get(0,'Diary'); dName = get(0,'DiaryFile');
cleanup = onCleanup(@() endSession(here,dState,dName,tdir));
f = fullfile(tdir,'tmp_test_boxcox_output.xlsx');
IN = struct('Y',exp(0.2*(X*beta + e)),'Xa',X);
E = quiet; E.TransStruct = [1 NaN NaN NaN]; E.HessEstFix = 3; E.OutputFile = f;
[txt,R] = evalc('BOXCOX(IN,E)');
assert(isfile(f) && strcmp(R.OutputFile,f),'7: results file and Results.OutputFile');
lines = strtrim(strsplit(strtrim(txt),newline));
last = lines(max(1,end-1):end);                    % a second line names the diary, if one is on
assert(any(startsWith(last,'Results saved to: ') & contains(last,'tmp_test_boxcox_output.xlsx')),'7: the end of the output names the file');
C = readcell(f);
assert(strcmp(C{1,1},'Box-Cox-exponential regression model') && abs(C{5,2} - R.DetailsA(1,1)) < 1e-9,'7: table in the results file');
k = find(strcmp(C(:,1),'LL at convergence'));
assert(isscalar(k) && abs(C{k,2} - R.LL) < 1e-6,'7: statistics in the results file');
assert(~isfield(estimate(IN,rmfield(E,'OutputFile')),'OutputFile'),'7: no file and no field unless asked for');
E.OutputFile = f(1:end-5);                         % an existing file is kept, also when the name has no extension; the other data show in the table
[txt,R1] = evalc('BOXCOX(struct(''Y'',2*IN.Y,''Xa'',X),E)');
C1 = readcell(R1.OutputFile);
assert(strcmp(R1.OutputFile,[f(1:end-5) '(1).xlsx']) && contains(txt,['Results saved to: ' R1.OutputFile]) && contains(txt,['The existing file is kept (EstimOpt.xlsOverwrite = 1 replaces it): ' f]) && isequaln(readcell(f),C) && ...
    abs(C1{strcmp(C1(:,1),'LL at convergence'),2} - R1.LL) < 1e-6,'7: an existing results file is kept');
E.xlsOverwrite = 1; E.OutputFile = f;
R1 = estimate(struct('Y',2*IN.Y,'Xa',X),E);
C1 = readcell(f);
assert(strcmp(R1.OutputFile,f) && abs(C1{strcmp(C1(:,1),'LL at convergence'),2} - R1.LL) < 1e-6 && numel(dir(fullfile(tdir,'*.xlsx'))) == 2,'7: xlsOverwrite = 1 replaces the results file');
E = rmfield(E,'xlsOverwrite');
E2 = E; E2.OutputFile = fullfile(tdir,'tmp_test_boxcox_output.csv'); R1 = estimate(IN,E2); R2 = estimate(IN,E2);
assert(strcmp(R2.OutputFile,strrep(R1.OutputFile,'.csv','(1).csv')) && isfile(R1.OutputFile) && isfile(R2.OutputFile),'7: an existing csv file is kept');
[~,tname] = fileparts(tdir);
E2 = E; E2.OutputFile = fullfile(tdir,'..',tname,'tmp_test_boxcox_output.xlsx');   % the same folder, named with ".."
[txt,R] = evalc('BOXCOX(IN,E2)');
lines = strsplit(txt,newline);
assert(isfile(R.OutputFile) && any(startsWith(lines,'Results saved to: ') & contains(lines,R.OutputFile)),'7: the line and Results.OutputFile give the same path');
% BOXCOX_loop: the file is written once and holds the run that is returned
delete(f);
rng(3,'twister');
[txt,R,LLs] = evalc('BOXCOX_loop(IN,E,3)');
C = readcell(f);
k = find(strcmp(C(:,1),'LL at convergence'));
assert(R.LL == max(LLs),'7: BOXCOX_loop returns the run with the highest log-likelihood');
assert(abs(C{k,2} - R.LL) <= 4*eps(R.LL) && max(abs(cell2mat(C(5:7,2)) - R.DetailsA(:,1))) <= 4*eps(max(abs(R.DetailsA(:,1)))), ...
    '7: BOXCOX_loop: the results file holds the returned run');
assert(numel(strfind(txt,'Results saved to: ')) == 1 && strcmp(R.OutputFile,f),'7: BOXCOX_loop names the results file once');
% a diary that was started in another folder is not reported at a place where it is not
if isequal(get(0,'Diary'),'off')
    cd(tdir);
    diary('tmp_test_boxcox_diary.txt');           % relative name: the file is in tdir
    cd(fileparts(tdir));
    [~,R] = evalc('BOXCOX(IN,E)');
    assert(isempty(R.OutputLog) || isfile(R.OutputLog),'7: Results.OutputLog names a file that exists, or is empty');
end

%% 8. BOXCOX_loop goes on when a run stops with an error
IN = struct('Y',X*beta + e,'Xa',X,'Xh',300*rand(n,1));
E = quiet; E.b0 = [beta; 1; 0]; E.MaxIter = 0;     % runs evaluated at their starting values: exp(2*theta*Xh) overflows for theta > 1.2
rng(1,'twister');
[txt,R,LLs] = evalc('BOXCOX_loop(IN,E,6)');
assert(any(isnan(LLs)) && isfinite(R.LL) && R.LL == max(LLs),'8: BOXCOX_loop with runs that stop with an error');
assert(numel(strfind(txt,' stopped: ')) == sum(isnan(LLs)),'8: a warning for each run that stopped');

%% 9. the maximum is reached also where fminunc stops before it (default starting values):
%     an exponential parameter shared by Y and both regressors; a negative exponential parameter of a regressor
T1 = X; T1(:,2:3) = exp(0.2*X(:,2:3));
T2 = X; T2(:,2) = exp(-0.8*X(:,2));
cases = {log(T1*[3;2;0.5] + 0.5*e)/0.2, [-1 NaN -1 -1],   [3;2;0.5; log(0.2); log(0.5)]
         T2*[8;2;0.5] + 0.1*e,          [NaN NaN -1 NaN], [8;2;0.5; -0.8; log(0.1)]};
for c = cases'
    IN = struct('Y',c{1},'Xa',X); TS = c{2}; truth = c{3};
    E = quiet; E.TransStruct = TS; E.HessEstFix = 3;
    R = estimate(IN,E);
    E.b0 = truth; E.FinDiffType = 'central';
    R2 = estimate(IN,E);
    nll = @(b) refNLL(IN.Y,IN.Xa,zeros(n,0),TS,b);
    assert(abs(R.LL + sum(nll(R.bhat))) < 1e-8*abs(R.LL) && R.LL > R2.LL - 1e-3,'9: log-likelihood of the maximum');
    assert(all(abs(R.bhat - R2.bhat) < 0.05*R2.std) && max(abs(R.std./R2.std - 1)) < 0.05,'9: estimates and standard errors');
    assert(R.gain < 1e-3 && all(abs(R.bhat - truth) < 4*R.std),'9: Results.gain and parameter recovery');
end

%% 10. badly conditioned models: a regressor that varies little around a large mean, a search that starts next to theta = 0 (where
%     fminunc also ends with FinDiffType = 'central'), a regressor with values near 0, a dummy that is 1 in one observation.
%     The maximum: least squares at the best value of the transformation parameter
d = double((1:n)' == 7);
x1 = 20 + (X(:,2) - 1)/2; x2 = 0.0025 + 0.05*(X(:,2) - 1);
L = X(:,[1 3])*[4;0.5] + 0.1*e;
cases = {L + 2*exp(-1.5*(x1 - 20)),    [X(:,1) x1 X(:,3)], [NaN NaN -1 NaN],     @(p) exp(p*(x1 - 20)), [-5 -0.1], []
         L + 2*exp(-0.8*X(:,2)),       X,                  [NaN NaN -1 NaN],     @(p) exp(p*X(:,2)),    [-4 -0.1], 2e-4
         L + log(x2),                  [X(:,1) x2 X(:,3)], [NaN NaN 1 NaN],      @(p) bc(x2,p),         [-1 1.1],  []
         L + 2*exp(-0.8*X(:,2)) + 3*d, [X d],              [NaN NaN -1 NaN NaN], @(p) exp(p*X(:,2)),    [-4 -0.1], []};
for c = cases'
    IN = struct('Y',c{1},'Xa',c{2});
    E = quiet; E.TransStruct = c{3};
    if ~isempty(c{6})
        T = [IN.Xa(:,1) c{4}(c{6}) IN.Xa(:,3)]; k = T\IN.Y; E.b0 = [k; c{6}; log(std(IN.Y - T*k))];
    end
    [txt,R] = evalc('BOXCOX(IN,E)');
    [~,f] = fminbnd(@(p) -olsLL(IN.Y,[IN.Xa(:,[1 3:end]) c{4}(p)]),c{5}(1),c{5}(2));
    assert(R.LL > -f - 1e-3,'10: log-likelihood of the maximum');
    assert(R.gain < 1e-3 && ~contains(txt,'WARNING'),'10: Results.gain at the maximum, no warning');
end
% the default standard error of the transformation parameter against the curvature of the profile likelihood (least squares for each
% value of the parameter). The second derivatives in the parameters themselves gave 0.3 to 1.9 times as much, or nothing, because
% the search ends a little before the maximum
for c = {-1, 20, @(p,x) exp(p*(x - 20)), -0.4; -1, 5, @(p,x) exp(p*(x - 5)), 0.8; 1, 5, @(p,x) bc(x,p), 0.4; 1, 20, @(p,x) 20*bc(x/20,p), 1.8}'
    [k,m,T,p] = c{:}; x3 = m + (X(:,2) - 1)/2;
    IN1 = struct('Y',X(:,[1 3])*[4;0.5] + 2*T(p,x3) + 0.1*e,'Xa',[X(:,1) x3 X(:,3)]); E = quiet; E.TransStruct = [NaN NaN k NaN];
    [txt,R] = evalc('BOXCOX(IN1,E)');
    se = profileSE(@(p) olsLL(IN1.Y,[X(:,[1 3]) T(p,x3)]),R.bhat(4),R.std(4));
    assert(R.gain < 1e-3 && ~contains(txt,'WARNING') && abs(R.std(4)/se - 1) < 0.01,'10: standard error %.4g of a transformation parameter, %.4g from the profile likelihood',R.std(4),se);
    assert(max(max(abs(R.ihess*R.hess - eye(5)))) < 1e-3,'10: Results.ihess is not the inverse of Results.hess');
end
% the scores of a dummy for one observation vanish at the maximum, also if this observation is the reference group of other dummies
E = quiet; E.TransStruct = NaN(1,5);
[txt,R] = evalc('BOXCOX(IN,E)');
assert(R.LL > olsLL(IN.Y,IN.Xa) - 1e-6 && R.gain < 1e-3 && ~contains(txt,'WARNING'),'10: linear model with a dummy for one observation');
IN = struct('Y',exp(L/4),'Xa',[X(:,1) (1-d).*(X(:,2) > 2) (1-d).*(X(:,2) <= 2) X(:,3)]); E.TransStruct(1) = 1;
[txt,R] = evalc('BOXCOX(IN,E)');
assert(R.gain < 1e-3 && ~contains(txt,'WARNING'),'10: dummies whose reference group is one observation');
% exponential transformation of Y in hundreds: at the default start, alpha = 1, exp(alpha*Y) is of the order of 1e90
IN = struct('Y',100*log(X*[3;1;0.5] + 0.3*e),'Xa',X); E = quiet; E.TransStruct = [-1 NaN NaN NaN];
[txt,R] = evalc('BOXCOX(IN,E)');
[~,f] = fminbnd(@(p) -olsLL(exp(exp(p)*IN.Y),X) - n*p - exp(p)*sum(IN.Y),-7,-3);
assert(R.LL > -f - 1e-3 && R.gain < 1e-3 && ~contains(txt,'WARNING'),'10: exponential transformation of Y in hundreds');
% a parameter without effect on the likelihood: gain NaN and a warning
IN = struct('Y',L,'Xa',[X(:,1) 0*x1 X(:,3)]); E.TransStruct = [NaN NaN -1 NaN];
[txt,R] = evalc('BOXCOX(IN,E)');
assert(isnan(R.gain) && contains(txt,'WARNING'),'10: parameter without effect on the likelihood');

%% 11. natural units: the example of the README with Y and with 1000*Y (there fminunc alone stops 32 units before the maximum)
rng(1,'twister'); x = 1 + 2*rand(2000,1);
IN = struct('Y',(1 + 0.5*(2 + x + 0.5*randn(2000,1))).^(1/0.5),'Xa',[ones(2000,1) x]);
E = quiet; E.TransStruct = [1 NaN NaN]; E.HessEstFix = 3;
R = estimate(IN,E);
IN.Y = 1000*IN.Y;
[txt,R2] = evalc('BOXCOX(IN,E)');
assert(abs((R2.LL - R2.LL0) - (R.LL - R.LL0)) < 1e-3 && abs(R2.bhat(3) - R.bhat(3)) < 0.01*R.std(3),'11: lambda and LL - LL0 do not depend on the units of Y');
assert(abs(R2.std(3)/R.std(3) - 1) < 0.01 && ~contains(txt,'WARNING'),'11: standard error of lambda in other units');
E.MaxIter = 2;                                    % the same model, stopped before the maximum: the Hessian is not positive definite
[txt,R] = evalc('BOXCOX(IN,E)');
assert(min(eig(R.hess)) < 0 && all(isnan(R.std)) && all(isnan(R.ihess(:))) && isreal(R.R),'11: no standard errors without a positive definite Hessian');
assert(contains(txt,'is not positive definite'),'11: warning that there are no standard errors');
end

%% ------------------------------------------------------------------ helpers
function R = estimate(IN,E) %#ok<INUSD>
[~,R] = evalc('BOXCOX(IN,E)');                     % keeps the estimation output off the screen
end

function endSession(folder,diaryState,diaryName,tdir)
if strcmp(diaryState,'off')                        % the test may have started a diary of its own
    diary off
    set(0,'DiaryFile',diaryName);
end
cd(folder);
[~,~] = rmdir(tdir,'s');
end

function [msg,id] = failure(IN,E) %#ok<INUSD>
msg = ''; id = '';
try
    evalc('BOXCOX(IN,E)');
catch problem
    msg = problem.message; id = problem.identifier;
end
end

function nll = refNLL(Y,Xa,Xh,TS,b)
% Per-observation negative log-likelihood, computed directly from the model:
%   t(Y) = sum_k beta_k t_k(X_k) + e,  e ~ N(0, s_i^2),  s_i = sigma * prod_m h_m(Xh_m)
% b = [beta; one transformation parameter per distinct number in TS, in order of first
%      appearance; log(sigma)].
TS = TS(:)'; K = size(Xa,2); H = size(Xh,2);
u = unique(TS(~isnan(TS)),'stable');
beta = b(1:K); p = b(K+1:K+numel(u)); ls = b(end);
par = NaN(1,numel(TS));
for j = 1:numel(TS)
    if ~isnan(TS(j)), par(j) = p(u == TS(j)); end
end
logJ = zeros(size(Y));                             % log of the Jacobian dt(Y)/dY
if isnan(TS(1))
    tY = Y;
elseif TS(1) > 0
    l = par(1);
    if l == 0, tY = log(Y); else, tY = (Y.^l - 1)/l; end
    logJ = (l - 1)*log(Y);
else
    a = exp(par(1)); tY = exp(a*Y); logJ = log(a) + a*Y;
end
tX = Xa;
for k = 1:K
    t = TS(1+k); q = par(1+k);
    if isnan(t), continue, end
    if t > 0
        if q == 0, tX(:,k) = log(Xa(:,k)); else, tX(:,k) = (Xa(:,k).^q - 1)/q; end
    else
        if TS(1) < 0 && t == TS(1), q = exp(q); end   % shared with Y: the same exp(.) parameter
        tX(:,k) = exp(q*Xa(:,k));
    end
end
sd = exp(ls)*ones(size(Y));
for k = 1:H
    t = TS(1+K+k); q = par(1+K+k);
    if t > 0
        if q == 0, sd = sd.*abs(log(Xh(:,k))); else, sd = sd.*abs((Xh(:,k).^q - 1)/q); end
    else
        sd = sd.*exp(q*Xh(:,k));
    end
end
nll = -log(normpdf(tY - tX*beta,0,sd)) - logJ;
end

function g = refGrad(nll,b)
p = numel(b); g = zeros(p,1); h = 1e-6*max(1,abs(b));
for j = 1:p
    d = zeros(p,1); d(j) = h(j);
    g(j) = (sum(nll(b+d)) - sum(nll(b-d)))/(2*h(j));
end
end

function [seB,seH] = refSE(nll,b)
% BHHH: outer product of central-difference scores; observed Hessian: central second differences
p = numel(b); h = 1e-6*max(1,abs(b)); S = zeros(numel(nll(b)),p);
for j = 1:p
    d = zeros(p,1); d(j) = h(j);
    S(:,j) = (nll(b+d) - nll(b-d))/(2*h(j));
end
seB = sqrt(diag(inv(S'*S)));
if nargout > 1
    f = @(x) sum(nll(x)); hh = 1e-4*max(1,abs(b)); Hm = zeros(p);
    for i = 1:p
        for j = i:p
            di = zeros(p,1); di(i) = hh(i); dj = zeros(p,1); dj(j) = hh(j);
            Hm(i,j) = (f(b+di+dj) - f(b+di-dj) - f(b-di+dj) + f(b-di-dj))/(4*hh(i)*hh(j));
            Hm(j,i) = Hm(i,j);
        end
    end
    seH = sqrt(diag(inv(Hm)));
end
end

function se = profileSE(LL,p,step)
% standard error of a parameter from the curvature of its profile log-likelihood: the same as from the inverse of the Hessian
h = 0.05*step;
se = 1/sqrt(-(LL(p + h) - 2*LL(p) + LL(p - h))/h^2);
end

function LL = olsLL(Y,X)
% log-likelihood of the linear model at its maximum
LL = -numel(Y)/2*(log(2*pi*mean((Y - X*(X\Y)).^2)) + 1);
end
