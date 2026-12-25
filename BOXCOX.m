function Results = BOXCOX(INPUT, varargin) % INPUT,EstimOpt
% BOXCOX  Maximum likelihood regression with Box-Cox or exponential transformations of
% the dependent variable and the regressors, optionally with a variance function.
%
%   Results = BOXCOX(INPUT,EstimOpt)
%
%   INPUT.Y    dependent variable (n-by-1)
%   INPUT.Xa   regressors (n-by-K); the constant is a column of ones
%   INPUT.Xh   optional: variables of the error variance (n-by-H)
%
%   EstimOpt   options, all of them optional, among others
%     TransStruct   one entry for Y, for each column of Xa and for each column of Xh:
%                   positive number - Box-Cox transformation, (v^lambda - 1)/lambda;
%                   negative number - exponential transformation, exp(theta*v);
%                   NaN or 0 - not transformed; equal numbers share one parameter
%     HessEstFix    covariance matrix: 3 inverse of the observed Hessian at the estimates
%                   (default), 1 BHHH, 2 BHHH with more accurate scores
%     NamesY, NamesA, NamesH   names for the table
%     OutputFile    name of a results file (none is written without it). An existing file is
%                   kept and the new one is <name>(1), <name>(2), ... (Results.OutputFile);
%                   xlsOverwrite = 1 replaces it
%
%   Results    estimates (bhat), standard errors (std; NaN if the matrix behind them is not
%              positive definite), log-likelihood (LL), the printed table (R_out) and more;
%              gain - above 0.001 or NaN if the maximum was not reached
%
% The model, all options, all fields of Results and an example are in README.md. Needs the
% Tools library (https://github.com/czaj/Tools). See also BOXCOX_loop.

% save BOXCOX_tmp
% return

tic

Results.R_out = {};
Results.R = [];
Results.bhat = [];
Results.stats = [];

format shortG;
format compact;


%% check input:


% check and assign input arguments
if nargin == 1 
    EstimOpt = [];
elseif nargin == 2
    EstimOpt = varargin{1};
else
    error('BOXCOX:inputs','BOXCOX takes one or two inputs: BOXCOX(INPUT,EstimOpt)')
end

disp(' ');
disp('__________________________________________________________________________________________________________________');
disp(' ');
disp('Box-Cox-Exp regression model ...')

% check heteroskedascity settings
if ~isfield(INPUT, 'Xh')
    INPUT.Xh = zeros(size(INPUT.Y,1),0);
end
EstimOpt.NVARH = size(INPUT.Xh,2);

if EstimOpt.NVARH == 0
    disp('with homoskedascity.')
else
    disp('with heteroskedascity.')
end


% check EstimOpt
if ~isfield(EstimOpt, 'EPS') || isempty(EstimOpt.EPS)
    EstimOpt.EPS = 1.e-12; % overall precision level
end
if ~isfield(EstimOpt, 'HessEstFix') || isempty(EstimOpt.HessEstFix)
    EstimOpt.HessEstFix = 3; % the observed Hessian, as in the other packages
end
if ~isscalar(EstimOpt.HessEstFix) || ~any(EstimOpt.HessEstFix == [0 1 2 3]) % any other value left Results.hess undefined after the estimation
    error('BOXCOX:HessEstFix','EstimOpt.HessEstFix must be 0, 1, 2 or 3 (see README, Standard errors)')
end
if exist('outputf','file') ~= 2 || (EstimOpt.HessEstFix > 1 && exist('jacobianest','file') ~= 2) % otherwise it stops later, without DERIVESTsuite after the estimation
    error('BOXCOX:Tools','BOXCOX needs the Tools library (https://github.com/czaj/Tools) on the path, with its subfolders: addpath(genpath(''<folder of Tools>''))')
end
if ~isfield(EstimOpt, 'NP') || isempty(EstimOpt.NP)
    EstimOpt.NP = size(INPUT.Y,1);
end
if ~isfield(EstimOpt, 'NVARA') || isempty(EstimOpt.NVARA)
    EstimOpt.NVARA = size(INPUT.Xa,2);
end
if ~isfield(EstimOpt, 'spacing') || isempty(EstimOpt.spacing)
    EstimOpt.spacing = 4;
end
if ~isfield(EstimOpt, 'precision') || isempty(EstimOpt.precision)
    EstimOpt.precision = 4;
end
if ~isfield(EstimOpt, 'xlsOverwrite') || isempty(EstimOpt.xlsOverwrite)
    EstimOpt.xlsOverwrite = 0; % an existing results file is kept
end

% set OptimOpt
OptimOpt = optimoptions('fminunc');
if isfield(EstimOpt, 'Algorithm') && ~isempty(EstimOpt.Algorithm)
    OptimOpt.Algorithm = EstimOpt.Algorithm;
else
    OptimOpt.Algorithm = 'quasi-newton'; %'trust-region';
    %OptimOpt.Algorithm = 'trust-region';
end
if isfield(EstimOpt, 'FinDiffType') && ~isempty(EstimOpt.FinDiffType)
    OptimOpt.FinDiffType = EstimOpt.FinDiffType;
else
    OptimOpt.FinDiffType = 'forward'; %central
end
if isfield(EstimOpt, 'GradObj') && ~isempty(EstimOpt.GradObj)
    OptimOpt.GradObj = EstimOpt.GradObj;
else
    OptimOpt.GradObj =  'off'; %'off';
end
if isfield(EstimOpt, 'Hessian') && ~isempty(EstimOpt.Hessian)
    if isequal(OptimOpt.Algorithm,'quasi-newton') && isequal(EstimOpt.Hessian,'user-supplied')
        cprintf(rgb('DarkOrange'), 'WARNING: Setting user-supplied Hessian off - quasi-newton algorithm does not use it anyway.\n')
        OptimOpt.Hessian = 'off';
    elseif isequal(EstimOpt.Hessian,'off')
        OptimOpt.Hessian = EstimOpt.Hessian;
    elseif isequal(OptimOpt.Algorithm,'trust-region')
        cprintf(rgb('DarkOrange'), 'WARNING: Incorrect Hessian specification - switching to ''user-supplied''\n')
        OptimOpt.Hessian = 'user-supplied';
    else %if isequal(OptimOpt.Algorithm,'quasi-newton')
        cprintf(rgb('DarkOrange'), 'WARNING: Incorrect Hessian specification - switching to ''off''\n')
        OptimOpt.Hessian = 'off';
    end
elseif isequal(OptimOpt.Algorithm,'trust-region')
    OptimOpt.Hessian = 'user-supplied';
else % isequal(OptimOpt.Algorithm,'quasi-newton')
	OptimOpt.Hessian = 'off';
end
if isfield(EstimOpt, 'MaxIter') && ~isempty(EstimOpt.MaxIter)
    OptimOpt.MaxIter = EstimOpt.MaxIter;
else
    OptimOpt.MaxIter =  1e6; % Maximum number of iterations allowed
end
if isfield(EstimOpt, 'MaxFunEvals') && ~isempty(EstimOpt.MaxFunEvals)
    OptimOpt.MaxFunEvals = EstimOpt.MaxFunEvals;
else
    OptimOpt.MaxFunEvals =  1e8; % Maximum number of function evaluations allowed (1000)
end
if isfield(EstimOpt,'TolFun') && ~isempty(EstimOpt.TolFun)
    OptimOpt.TolFun = EstimOpt.TolFun; % df / gradient precision level
elseif isfield(EstimOpt,'EPS')
    OptimOpt.TolFun = EstimOpt.EPS;
end
if isfield(EstimOpt,'TolX') && ~isempty(EstimOpt.TolX)
    OptimOpt.TolX = EstimOpt.TolX; % step precision level
elseif isfield(EstimOpt,'EPS')
    OptimOpt.TolX = EstimOpt.EPS;
end
if isfield(EstimOpt,'FunValCheck') && ~isempty(EstimOpt.FunValCheck)
    OptimOpt.FunValCheck = EstimOpt.FunValCheck;
else
    OptimOpt.FunValCheck = 'on';
end
if isfield(EstimOpt,'Diagnostics') && ~isempty(EstimOpt.Diagnostics)
    OptimOpt.Diagnostics = EstimOpt.Diagnostics;
else
    OptimOpt.Diagnostics = 'on';
end
OptimOpt.OutputFcn = @outputf;



% check transformation settings

if ~isfield(EstimOpt, 'TransStruct') || isempty(EstimOpt.TransStruct)
    cprintf(rgb('DarkOrange'), 'WARNING: Transformation structure not specified - assuming no transformation\n');
	EstimOpt.TransStruct = NaN(1, EstimOpt.NVARA+1);
	if EstimOpt.NVARH > 0
%         cprintf(rgb('DarkOrange'), 'WARNING: Assuming exponential transformation for heteroskedascity\n');
        EstimOpt.TransStruct = [EstimOpt.TransStruct, -(1:EstimOpt.NVARH)];
	end
elseif length(EstimOpt.TransStruct) ~= (1 + EstimOpt.NVARA + EstimOpt.NVARH) && length(EstimOpt.TransStruct) ~= (1 + EstimOpt.NVARA)
    error('Incorrect length of transformation parameter indicators (EstimOpt.TransStruct)')
else
    EstimOpt.TransStruct(EstimOpt.TransStruct == 0) = NaN;
    if length(EstimOpt.TransStruct) == (1 + EstimOpt.NVARA) && EstimOpt.NVARH > 0
        if any(EstimOpt.TransStruct < 0)
            ind_tmp = min(EstimOpt.TransStruct(EstimOpt.TransStruct < 0)) - 1;
        else
            ind_tmp = -1;
        end
        EstimOpt.TransStruct = [EstimOpt.TransStruct, ind_tmp:-1:(ind_tmp - EstimOpt.NVARH + 1)];
        cprintf(rgb('DarkOrange'), 'WARNING: Assuming exponential transformation for heteroskedascity\n');
    elseif length(EstimOpt.TransStruct) == (1 + EstimOpt.NVARA + EstimOpt.NVARH) && EstimOpt.NVARH > 0 && any(isnan(EstimOpt.TransStruct(EstimOpt.NVARA+2:end)))
        error('Model with heteroskedascity requires specifying transformation parameters structure')
    end
    EstimOpt.TransStruct = EstimOpt.TransStruct(:)';
end

% replace transformation parameter names
EstimOpt.TransStructNew = NaN(size(EstimOpt.TransStruct));
kb = 1;
kb_used = [];
ke = -1;
ke_used = [];
for i = 1:length(EstimOpt.TransStruct)
	if ~isnan(EstimOpt.TransStruct(i))
        if EstimOpt.TransStruct(i) > 0 && ~any(EstimOpt.TransStruct(i) == kb_used)            
            if i == 1
                EstimOpt.TransStructNew(EstimOpt.TransStruct == EstimOpt.TransStruct(i)) = Inf; 
            else
                EstimOpt.TransStructNew(EstimOpt.TransStruct == EstimOpt.TransStruct(i)) = kb;
                kb = kb + 1;
            end
            kb_used = [kb_used, EstimOpt.TransStruct(i)];            
        elseif EstimOpt.TransStruct(i) < 0 && ~any(EstimOpt.TransStruct(i) == ke_used)
            if i == 1
                EstimOpt.TransStructNew(EstimOpt.TransStruct == EstimOpt.TransStruct(i)) = -Inf;
            else                
                EstimOpt.TransStructNew(EstimOpt.TransStruct == EstimOpt.TransStruct(i)) = ke;
                ke = ke - 1;
            end
            ke_used = [ke_used, EstimOpt.TransStruct(i)];
        end         
	end
end

k = 1;
kb_used = [];
ke_used = [];
EstimOpt.TransStructX = zeros(1, sum(~isnan(EstimOpt.TransStructNew),2));
for i = 1:length(EstimOpt.TransStruct)
	if ~isnan(EstimOpt.TransStruct(i))
        if EstimOpt.TransStruct(i) > 0 && ~any(EstimOpt.TransStruct(i) == kb_used)            
            EstimOpt.TransStructX(EstimOpt.TransStruct(~isnan(EstimOpt.TransStruct)) == EstimOpt.TransStruct(i)) = k;
            k = k + 1;
            kb_used = [kb_used, EstimOpt.TransStruct(i)];
        elseif EstimOpt.TransStruct(i) < 0 && ~any(EstimOpt.TransStruct(i) == ke_used)
            ke_used = [ke_used, EstimOpt.TransStruct(i)];
            EstimOpt.TransStructX(EstimOpt.TransStruct(~isnan(EstimOpt.TransStruct)) == EstimOpt.TransStruct(i)) = k;
            k = k + 1;
        end
	end
end

EstimOpt.TransUnique = unique(EstimOpt.TransStructNew(~isnan(EstimOpt.TransStructNew)));
EstimOpt.TransActive0 = ones(size(EstimOpt.TransStruct));
EstimOpt.TransActive0(isnan(EstimOpt.TransStruct)) = 0;
EstimOpt.TransActive0(EstimOpt.TransStruct == 0) = 0;

for i = 1:length(EstimOpt.TransUnique)
    idx = (EstimOpt.TransStructNew == EstimOpt.TransUnique(i)); ...
    idx(find(idx,1,'first')) = 0; ...
    EstimOpt.TransActive0(idx) = 0;  
end

if isfield(EstimOpt, 'TransActive') && ~isempty(EstimOpt.TransActive)
    EstimOpt.TransActive = EstimOpt.TransActive(:)';
    if length(EstimOpt.TransActive) ~= length(EstimOpt.TransStruct)
        error('Incorrect length of transformation parameters restrictions (EstimOpt.TransActive)')
    elseif any(EstimOpt.TransActive - EstimOpt.TransActive0 > 0)
        cprintf(rgb('DarkOrange'), 'WARNING: Transformation parameters restrictions incorrect - ignoring user input\n');
        EstimOpt.TransActive = EstimOpt.TransActive0;
    end
else
    EstimOpt.TransActive = EstimOpt.TransActive0;
end

if isfield(EstimOpt, 'NotActive') == 0 || numel(EstimOpt.NotActive) == 0 || length(EstimOpt.NotActive) ~= sum(EstimOpt.TransActive == 0 & EstimOpt.TransActive0 == 1,2)
    if any(EstimOpt.TransActive == 0 & EstimOpt.TransActive0 == 1)
        error('BOXCOX:NotActive','EstimOpt.TransActive fixes %d transformation parameter(s): give their values in EstimOpt.NotActive (one for each, in the order of EstimOpt.TransStruct)',sum(EstimOpt.TransActive == 0 & EstimOpt.TransActive0 == 1,2))
    end
    EstimOpt.NotActive = zeros(1,0);
else
    EstimOpt.NotActive = EstimOpt.NotActive(:)';
end

% check variable ranges ...
if sum([any(INPUT.Xa(:, EstimOpt.TransStruct(2:EstimOpt.NVARA+1) > 0) <= 0) , any(INPUT.Y <= 0) && EstimOpt.TransStruct(1) > 0]) > 0
 	error('Box-Cox transformed variables must be strictly greater than zero')
end
if EstimOpt.NVARH > 0 && sum(any(min(INPUT.Xh(:,EstimOpt.TransStruct(EstimOpt.NVARA+2:end) > 0)) <= 1),2) > 0
    cprintf(rgb('DarkOrange'), 'WARNING: Box-Cox transformed heteroskedascity variables must be greater than one - adding a constant\n');
    Min_tmp = min(INPUT.Xh(:,EstimOpt.TransStruct(EstimOpt.NVARA+2:end) > 0));
    INPUT.Xh(:,EstimOpt.TransStruct(EstimOpt.NVARA+2:end) > 0) = INPUT.Xh(:,EstimOpt.TransStruct(EstimOpt.NVARA+2:end) > 0) + (1.01 - Min_tmp(ones(size(INPUT.Xh,1),1),:));
end
% if EstimOpt.NVARH > 0 && any(EstimOpt.TransStruct(EstimOpt.NVARA+2:end) > 0)
%     INPUT.Xh(:,EstimOpt.TransStruct(EstimOpt.NVARA+2:end) > 0) = INPUT.Xh(:,EstimOpt.TransStruct(EstimOpt.NVARA+2:end) > 0).^2;
% end

% check names 
for nm = {'NamesA','NamesY','NamesH'} % names given as a string array or as a character vector
    if isfield(EstimOpt,nm{1}) && (isstring(EstimOpt.(nm{1})) || ischar(EstimOpt.(nm{1})))
        EstimOpt.(nm{1}) = cellstr(EstimOpt.(nm{1}));
    end
end
if isfield(EstimOpt,'NamesA') == 0 || isempty(EstimOpt.NamesA) || length(EstimOpt.NamesA) ~= EstimOpt.NVARA
    EstimOpt.NamesA = (1:EstimOpt.NVARA)';
    EstimOpt.NamesA = cellstr(num2str(EstimOpt.NamesA));
elseif size(EstimOpt.NamesA,1) ~= EstimOpt.NVARA
    EstimOpt.NamesA = EstimOpt.NamesA';
end

if isfield(EstimOpt,'NamesY') == 0 || isempty(EstimOpt.NamesY) || length(EstimOpt.NamesY) ~= 1
    EstimOpt.NamesY = cellstr('Y');
end

if EstimOpt.NVARH > 0
    if isfield(EstimOpt,'NamesH') == 0 || isempty(EstimOpt.NamesH) || length(EstimOpt.NamesH) ~= EstimOpt.NVARH
        EstimOpt.NamesH = (1:EstimOpt.NVARH)';
        EstimOpt.NamesH = cellstr(num2str(EstimOpt.NamesH));
    elseif size(EstimOpt.NamesH,1) ~= (EstimOpt.NVARH)
        EstimOpt.NamesH = EstimOpt.NamesH';
    end
end

for n = 1:1+EstimOpt.NVARA+EstimOpt.NVARH
    if isnan(EstimOpt.TransStruct(n))
        EstimOpt.NamesTS{n,1} = NaN;
    elseif EstimOpt.TransStructNew(n) > 0
        if EstimOpt.TransStructNew(n) == Inf
            EstimOpt.NamesTS{n,1} = ['Lambda' num2str(0)];
        else
            EstimOpt.NamesTS{n,1} = ['Lambda' num2str(EstimOpt.TransStructNew(n))];
        end
    elseif EstimOpt.TransStructNew(n) < 0
        if EstimOpt.TransStructNew(n) == -Inf
            EstimOpt.NamesTS{n,1} = ['Theta' num2str(0)];
        else
            EstimOpt.NamesTS{n,1} = ['Theta' num2str(-EstimOpt.TransStructNew(n))];
        end
    end
end

EstimOpt.NVARBCt = sum(EstimOpt.TransActive(1:EstimOpt.NVARA+1) == 1);
EstimOpt.NVARBCh = sum(EstimOpt.TransActive(EstimOpt.NVARA+2:end) == 1);

% all positions of the estimated transformation parameters (a parameter shared by several variables has several)
ts_act = EstimOpt.TransActive(EstimOpt.TransActive0 == 1); ...
EstimOpt.TransActiveAll = zeros(size(EstimOpt.TransStruct)); ...
EstimOpt.TransActiveAll(~isnan(EstimOpt.TransStruct)) = ts_act(EstimOpt.TransStructX);

warning off MATLAB:mir_warning_maybe_uninitialized_temporary


%% starting values 


% if exist('B_backup','var') && ~isempty(B_backup) && size(B_backup,1) == EstimOpt.NVARA + EstimOpt.NVARBCt + 1 + EstimOpt.NVARBCh
%     b0 = B_backup(:);
%     disp('Using the starting values from Backup')
% elseif ~isempty('EstimOpt') && isfield(EstimOpt,'b0') && ~isempty(EstimOpt.b0) % starting values provided
if ~isempty('EstimOpt') && isfield(EstimOpt,'b0') && ~isempty(EstimOpt.b0) % starting values provided
    if length(EstimOpt.b0) ~= EstimOpt.NVARA + EstimOpt.NVARBCt + 1 + EstimOpt.NVARBCh
        cprintf(rgb('DarkOrange'), 'WARNING: Incorrect no. of starting values or model specification - ignoring user starting values\n');
    else
        b0 = EstimOpt.b0(:);
    end
end
if  ~exist('b0','var')
    disp('Using linear regression estimates as starting values')
    [b0, ~, ~, ~, stats] = regress(INPUT.Y,INPUT.Xa);
    
%     b0 = [b0; ones(EstimOpt.NVARBCt,1); zeros(EstimOpt.NVARBCh,1); log((stats(4))^0.5)]; 
%     b0 = [b0; exp(1)*ones(EstimOpt.NVARBCt,1); ones(EstimOpt.NVARBCh,1); log((stats(4))^0.5)];
%     btmp1 = 0.01 .* ones(EstimOpt.NVARH,1); % linear coefficients for heteroskedascity parameters
    btmp2 = ones(EstimOpt.NVARBCt,1); % transformation parameters for NVARA
    btmp2(EstimOpt.TransStructNew(EstimOpt.TransActive(1:EstimOpt.NVARA+1) == 1) < 0) = 0; % exponentiation parameters    
    btmp3 = ones(EstimOpt.NVARBCh,1); % transformation parameters for NVARH
    btmp3(EstimOpt.TransStructNew(EstimOpt.NVARA + 1 + find(EstimOpt.TransActive(EstimOpt.NVARA+2:end) == 1)) < 0) = 0; % exponentiation parameters
    b0 = [b0; btmp2; btmp3; log((stats(4))^0.5)];

%     ones(EstimOpt.NVARBCt,1); % transformation parameters for NVARA
%     btmp1(EstimOpt.TransStructNew(EstimOpt.TransActive(1:EstimOpt.NVARA+1) == 1) < 0) = 0; % exponentiation parameters
%     
%     .* EstimOpt.NVARBCt
%         ; zeros(EstimOpt.NVARBCh,1)
%     l = 1;
%     btmp = ones(EstimOpt.NVARBCt + EstimOpt.NVARBCh,1);
%     for i = 1:length(EstimOpt.TransStruct)
%         if EstimOpt.TransActive(i) == 1
%             if EstimOpt.TransStruct(i) < 0 && i == 1
%                 btmp(l) = log(0.1); 
%             elseif EstimOpt.TransStruct(i) < 0
%                 btmp(l) = 0.1;
%             end
%             l = l+1;
%         end
%     end
%     b0 = [b0; btmp; log((stats(4))^0.5)]; 
%     b0 = [b0; exp(1)*ones(EstimOpt.NVARBCt,1); ones(EstimOpt.NVARBCh,1); log((stats(4))^0.5)]; 
end
% EstimOpt.Active_ind = find(EstimOpt.TransActive0 == 1 && EstimOpt.TransActive == 0);
% EstimOpt.TransActive0(EstimOpt.Active_ind) = b0(EstimOpt.NVARA + EstimOpt.Active_ind);

%% Estimating LL0


OptimOpt_0 = optimoptions('fminunc');
OptimOpt_0.Algorithm = 'quasi-newton';
OptimOpt_0.GradObj = 'off';
OptimOpt_0.Hessian = 'off';
OptimOpt_0.Display = 'off';
OptimOpt_0.FunValCheck = 'off'; 
OptimOpt_0.Diagnostics = 'off';

LLfun0 = @(B) EstimOpt.NP*(0.5*log(2*pi) + B(2)) + 0.5*sum(((INPUT.Y - B(1)).^2)/exp(2*B(2)),1);
       
[b00, ~, ~, ~, stats0] = regress(INPUT.Y,ones(size(INPUT.Y)));
[Results.bhat0, LL0] = fminunc(LLfun0, [b00;log((stats0(4))^0.5)],OptimOpt_0);

Results.LL0 = -LL0;


%% estimation

disp(' ')
LLfun = @(B) LL_boxcox_MATlike(INPUT.Y,INPUT.Xa,INPUT.Xh,EstimOpt,OptimOpt,B);
if EstimOpt.HessEstFix == 0
    [Results.bhat,LL,Results.exitf,Results.output,Results.g,Results.hess] = fminunc(LLfun,b0,OptimOpt);
else
    [Results.bhat,LL,Results.exitf,Results.output,Results.g] = fminunc(LLfun,b0,OptimOpt);
end      

% In badly conditioned models fminunc gets stuck before the maximum, with the same exit flag (5) as at the maximum.
% The gain in the log-likelihood that one more step promises tells the two apart. The search then goes on with BHHH steps:
% from the linear model, because fminunc may have led to a region without a way out, and from the point where fminunc stopped.
[~,~,~,Results.gain] = BHHH_steps(INPUT,EstimOpt,Results.bhat,0);
if ~(Results.gain <= 1e-3) && Results.exitf ~= 0 % exitf = 0: limit of iterations
    [b_2,LL_2,g_2,gain_2,n_2] = BHHH_steps(INPUT,EstimOpt,[],200);
    n_max = 1000;
    if gain_2 <= 1e-3 % a maximum is known: a short search from the other point
        n_max = 200;
    end
    [b_tmp,LL_tmp,g_tmp,Results.gain,n_step] = BHHH_steps(INPUT,EstimOpt,Results.bhat,n_max);
    from = '';
    if n_2 > 0 && LL_2 < LL_tmp - 1e-6
        b_tmp = b_2;
        LL_tmp = LL_2;
        g_tmp = g_2;
        Results.gain = gain_2;
        n_step = n_2;
        from = ' from the linear model';
    end
    if n_step > 0
        cprintf(rgb('DarkOrange'), 'fminunc stopped before the maximum of the likelihood. The search went on: %d BHHH steps%s, log-likelihood %+.6g\n', n_step, from, LL - LL_tmp)
        Results.bhat = b_tmp;
        LL = LL_tmp;
        Results.g = g_tmp;
        if EstimOpt.HessEstFix == 0 % the Hessian belongs to the point where fminunc stopped
            [Results.bhat,LL,Results.exitf,Results.output,Results.g,Results.hess] = fminunc(LLfun,b_tmp,OptimOpt);
        end
    end
end
if isnan(Results.gain)
    cprintf(rgb('DarkOrange'), 'WARNING: At the estimates the log-likelihood does not depend on one of the parameters, or its derivatives overflow: the maximum may not have been reached\n')
elseif Results.gain > 1e-3
    cprintf(rgb('DarkOrange'), 'WARNING: The maximum of the likelihood was not reached: one more step promises a gain of %.4f in the log-likelihood\n', Results.gain)
end

% save est_out


%% Output


Results.LL = -LL;
Results.b0_old = b0;

bt_tmp = zeros(sum(EstimOpt.TransActive0 == 1,2),1); ...
bt_tmp(EstimOpt.TransActive(EstimOpt.TransActive0 == 1) == 0) = EstimOpt.NotActive;
bt_tmp(EstimOpt.TransActive(EstimOpt.TransActive0 == 1) == 1) = Results.bhat(EstimOpt.NVARA+1:EstimOpt.NVARA+EstimOpt.NVARBCt+EstimOpt.NVARBCh);
Results.bhat = [Results.bhat(1:EstimOpt.NVARA); bt_tmp; Results.bhat(end)];

bt_tmp = NaN(1 + EstimOpt.NVARA + EstimOpt.NVARH,1); ...
bt_tmp(~isnan(EstimOpt.TransStructNew)) = Results.bhat(EstimOpt.TransStructX + EstimOpt.NVARA); ...
Results.bhat_full = [Results.bhat(1:EstimOpt.NVARA); bt_tmp; Results.bhat(end)];

if EstimOpt.HessEstFix == 1
	f = LL_boxcox(INPUT.Y,INPUT.Xa,INPUT.Xh,EstimOpt,Results.bhat_full);...
	Results.jacobian_full = numdiff(@(B) LL_boxcox(INPUT.Y,INPUT.Xa,INPUT.Xh,EstimOpt,B),f,Results.bhat_full,isequal(OptimOpt.FinDiffType,'central'),[ones(1,EstimOpt.NVARA),EstimOpt.TransActiveAll,1]);
elseif EstimOpt.HessEstFix == 2
	Results.jacobian_full = jacobianest(@(B) LL_boxcox(INPUT.Y,INPUT.Xa,INPUT.Xh,EstimOpt,B),Results.bhat_full);
elseif EstimOpt.HessEstFix == 3
	b_est = Results.bhat([ones(1,EstimOpt.NVARA),EstimOpt.TransActive(EstimOpt.TransActive0 == 1),1] == 1); ... % the estimated parameters only
	[Results.hess,Results.ihess,p_h] = observed_hessian(INPUT,EstimOpt,b_est,Results.gain <= 1e-3);
end
if EstimOpt.HessEstFix == 1 || EstimOpt.HessEstFix == 2
    Results.jacobian = Results.jacobian_full; ...
    ts_pos = EstimOpt.NVARA + find(~isnan(EstimOpt.TransStruct)); ...
    for i = 1:max(EstimOpt.TransStructX) % score of a shared transformation parameter = sum over all its positions
        idx = ts_pos(EstimOpt.TransStructX == i); ...
        Results.jacobian(:,idx(1)) = sum(Results.jacobian_full(:,idx),2);
    end
    Results.jacobian(:,[ones(1,EstimOpt.NVARA),EstimOpt.TransActive,1] == 0) = []; ...
    Results.hess = Results.jacobian'*Results.jacobian;
end

if EstimOpt.HessEstFix ~= 3
    Results.ihess = inv(Results.hess);
    [~,p_h] = chol(unit_diagonal(Results.hess));
end
if p_h > 0 || ~all(diag(Results.ihess) > 0) % the inverse is not a covariance matrix: negative variances, imaginary standard errors
    cprintf(rgb('DarkOrange'), 'WARNING: The matrix behind the standard errors (HessEstFix = %d) is not positive definite: the estimates are not at a maximum of the likelihood, a parameter is not identified, or the matrix is inaccurate. Standard errors are not available (NaN)\n', EstimOpt.HessEstFix)
    Results.ihess(:) = NaN;
end
Results.std = sqrt(diag(Results.ihess));

std_tmp = zeros(sum(EstimOpt.TransActive0 == 1,2),1); ...
std_tmp(EstimOpt.TransActive(EstimOpt.TransActive0 == 1) == 0) = NaN;
std_tmp(EstimOpt.TransActive(EstimOpt.TransActive0 == 1) == 1) = Results.std(EstimOpt.NVARA+1:EstimOpt.NVARA+EstimOpt.NVARBCt+EstimOpt.NVARBCh);
Results.std = [Results.std(1:EstimOpt.NVARA); std_tmp; Results.std(end)];

std_tmp = NaN(1 + EstimOpt.NVARA + EstimOpt.NVARH,1); ...
std_tmp(~isnan(EstimOpt.TransStruct)) = Results.std(EstimOpt.TransStructX + EstimOpt.NVARA); ...
Results.std_full = [Results.std(1:EstimOpt.NVARA); std_tmp; Results.std(end)];

Results.DetailsA = [Results.bhat(1:EstimOpt.NVARA) , Results.std(1:EstimOpt.NVARA) , pv(Results.bhat(1:EstimOpt.NVARA) , Results.std(1:EstimOpt.NVARA))];

Results.DetailsTS = [Results.bhat_full(EstimOpt.NVARA+1:EstimOpt.NVARA*2+1) , Results.std_full(EstimOpt.NVARA+1:EstimOpt.NVARA*2+1) , pv(Results.bhat_full(EstimOpt.NVARA+1:EstimOpt.NVARA*2+1) , Results.std_full(EstimOpt.NVARA+1:EstimOpt.NVARA*2+1))];
if any(EstimOpt.TransStruct(1:EstimOpt.NVARA+1) < 0)
    bx = bt_tmp(1:EstimOpt.NVARA+1);
    stdx = std_tmp(1:EstimOpt.NVARA+1);
    Results.DetailsTS(EstimOpt.TransStruct(1:EstimOpt.NVARA+1) < 0,:) = [exp(bx(EstimOpt.TransStruct(1:EstimOpt.NVARA+1) < 0)), exp(bx(EstimOpt.TransStruct(1:EstimOpt.NVARA+1) < 0)).*stdx(EstimOpt.TransStruct(1:EstimOpt.NVARA+1) < 0), pv(exp(bx(EstimOpt.TransStruct(1:EstimOpt.NVARA+1) < 0)), exp(bx(EstimOpt.TransStruct(1:EstimOpt.NVARA+1) < 0)).*stdx(EstimOpt.TransStruct(1:EstimOpt.NVARA+1) < 0))];
end
if EstimOpt.TransStruct(1) < 0 
    indx = find(EstimOpt.TransStruct(2:EstimOpt.NVARA+1) == EstimOpt.TransStruct(1))';
    Results.DetailsTS([1; 1+indx],:) = [exp(exp(bt_tmp([1; 1+indx]))), exp(bt_tmp([1; 1+indx]) + exp(bt_tmp([1; 1+indx]))).*std_tmp([1; 1+indx]), pv(exp(exp(bt_tmp([1; 1+indx]))), exp(bt_tmp([1; 1+indx]) + exp(bt_tmp([1; 1+indx]))).*std_tmp([1; 1+indx]))];
end
Results.DetailsSIG = [exp(Results.bhat(end)) , exp(Results.bhat(end))*Results.std(end) , pv(exp(Results.bhat(end)) , exp(Results.bhat(end))*Results.std(end))];

if EstimOpt.NVARH > 0
	bx = bt_tmp(EstimOpt.NVARA+2:end);
	stdx = std_tmp(EstimOpt.NVARA+2:end);
	Results.DetailsHet = [Results.bhat_full(EstimOpt.NVARA*2+2:end-1) , Results.std_full(EstimOpt.NVARA*2+2:end-1) , pv(Results.bhat_full(EstimOpt.NVARA*2+2:end-1) , Results.std_full(EstimOpt.NVARA*2+2:end-1))];
	if any(EstimOpt.TransStruct(EstimOpt.NVARA+2:end) < 0)
        Results.DetailsHet(EstimOpt.TransStruct(EstimOpt.NVARA+2:end) < 0,:) = [exp(bx(EstimOpt.TransStruct(EstimOpt.NVARA+2:end) < 0)), exp(bx(EstimOpt.TransStruct(EstimOpt.NVARA+2:end) < 0)).*stdx(EstimOpt.TransStruct(EstimOpt.NVARA+2:end) < 0), pv(exp(bx(EstimOpt.TransStruct(EstimOpt.NVARA+2:end) < 0)), exp(bx(EstimOpt.TransStruct(EstimOpt.NVARA+2:end) < 0)).*stdx(EstimOpt.TransStruct(EstimOpt.NVARA+2:end) < 0))];
	end
else
    Results.DetailsHet = [];
end

Results.R = [Results.DetailsA; Results.DetailsTS; Results.DetailsHet; Results.DetailsSIG];

EstimOpt.params = length(Results.bhat) - length(EstimOpt.NotActive);
Results.stats = [Results.LL0; Results.LL; 1-Results.LL/Results.LL0; ((2*EstimOpt.params-2*Results.LL) + 2*EstimOpt.params*(EstimOpt.params+1)/(EstimOpt.NP-EstimOpt.params-1))/EstimOpt.NP; EstimOpt.NP; EstimOpt.params];
if EstimOpt.NVARH > 0
    Results.R_out = cell(4+EstimOpt.NVARA+3+2+EstimOpt.NVARH,11);
else
    Results.R_out = cell(4+EstimOpt.NVARA+3,11);
end
Results.R_out(1,1) = {'Box-Cox-exponential regression model'};
Results.R_out(2,2) = {'Linear coefficients'};
Results.R_out(2,6) = {'Transformation coefficients'};
Results.R_out(3,1:11) = [{'var'},{'coef.'},{'sig.'},{'st.err.'},{'p-value'},{'param.'},{'active'},{'coef.'},{'sig.'},{'st.err.'},{'p-value'}];
Results.R_out(4,1) = EstimOpt.NamesY;
Results.R_out(5:EstimOpt.NVARA+4,1) = EstimOpt.NamesA;
Results.R_out(5:EstimOpt.NVARA+4,2) = num2cell(Results.DetailsA(:,1));
Results.R_out(5:EstimOpt.NVARA+4,3) = cellstr(star_sig(Results.DetailsA(:,3)));
Results.R_out(5:EstimOpt.NVARA+4,4:5) = num2cell(Results.DetailsA(:,2:3));
Results.R_out(4:EstimOpt.NVARA+4,6) = EstimOpt.NamesTS(1:EstimOpt.NVARA+1);
Results.R_out(4:EstimOpt.NVARA+4,7) = num2cell(EstimOpt.TransActive(1:EstimOpt.NVARA+1)');
Results.R_out(4:EstimOpt.NVARA+4,8) = num2cell(Results.DetailsTS(:,1));
Results.R_out(4:EstimOpt.NVARA+4,9) = star_sig_cell(Results.DetailsTS(:,3));
Results.R_out(4:EstimOpt.NVARA+4,10:11) = num2cell(Results.DetailsTS(:,2:3));
Results.R_out(EstimOpt.NVARA+5,2) = {'Standard deviation of the error parameter'};
Results.R_out(EstimOpt.NVARA+6,1:5) = [{'var'},{'coef.'},{'sig.'},{'st.err.'},{'p-value'}];
Results.R_out(EstimOpt.NVARA+7,1) = {'Sigma'};
Results.R_out(EstimOpt.NVARA+7,2) = num2cell(Results.DetailsSIG(:,1));
Results.R_out(EstimOpt.NVARA+7,3) = star_sig_cell(Results.DetailsSIG(:,3));
Results.R_out(EstimOpt.NVARA+7,4:5) = num2cell(Results.DetailsSIG(:,2:3));
if EstimOpt.NVARH > 0
    Results.R_out(EstimOpt.NVARA+8,6) = {'Heteroskedascity parameters'};
    Results.R_out(EstimOpt.NVARA+9,1:11) = [{'var'},{''},{''},{''},{''},{'param.'},{'active'},{'coef.'},{'sig.'},{'st.err.'},{'p-value'}];
    Results.R_out(EstimOpt.NVARA+10:EstimOpt.NVARA+9+EstimOpt.NVARH,1) = EstimOpt.NamesH;
    Results.R_out(EstimOpt.NVARA+10:EstimOpt.NVARA+9+EstimOpt.NVARH,6) = EstimOpt.NamesTS(1+EstimOpt.NVARA+1:end);
    Results.R_out(EstimOpt.NVARA+10:EstimOpt.NVARA+9+EstimOpt.NVARH,7) = num2cell(EstimOpt.TransActive(EstimOpt.NVARA+2:end)');
%     num2cell((EstimOpt.TransActive(EstimOpt.NVARA+2:end)').*((EstimOpt.TransStruct(EstimOpt.NVARA+2:end)>0)'-(EstimOpt.TransStruct(EstimOpt.NVARA+2:end)<0)'));
    Results.R_out(EstimOpt.NVARA+10:EstimOpt.NVARA+9+EstimOpt.NVARH,9) = star_sig_cell(Results.DetailsHet(:,3));
    Results.R_out(EstimOpt.NVARA+10:EstimOpt.NVARA+9+EstimOpt.NVARH,[8,10,11]) = num2cell(Results.DetailsHet);
end

s = EstimOpt.spacing;
prec = EstimOpt.precision;
c1 = [Results.R_out(4:EstimOpt.NVARA+4,1);Results.R_out(EstimOpt.NVARA+10:EstimOpt.NVARA+9+EstimOpt.NVARH,1)];
s1 = max(cellfun(@(x) numel(x), c1));
c2 = [Results.R_out(5:EstimOpt.NVARA+4,2);Results.R_out(EstimOpt.NVARA+7,2);Results.R_out(EstimOpt.NVARA+10:EstimOpt.NVARA+9+EstimOpt.NVARH,2)];
c2 = c2(cellfun(@(x) ~isempty(x),c2));
c2 = c2(cellfun(@(x) isfinite(x),c2)); 
s2 = max([max(cellfun(@(x) floor(log10(max(abs(x)))), c2))+1,1])+prec+1;
c4 = [Results.R_out(5:EstimOpt.NVARA+4,4);Results.R_out(EstimOpt.NVARA+7,4);Results.R_out(EstimOpt.NVARA+10:EstimOpt.NVARA+9+EstimOpt.NVARH,4)];
c4 = c4(cellfun(@(x) ~isempty(x),c4));
c4 = c4(cellfun(@(x) isfinite(x),c4)); 
s4 = max([max(cellfun(@(x) floor(log10(max(abs(x)))), c4))+1,1])+prec+1;
c6 = [Results.R_out(4:EstimOpt.NVARA+4,6);Results.R_out(EstimOpt.NVARA+10:EstimOpt.NVARA+9+EstimOpt.NVARH,6)];
s6 = max(max(cellfun(@(x) numel(x), c6 ),6+1));
s7 = max(7,s);
c8 = [Results.R_out(5:EstimOpt.NVARA+4,8);Results.R_out(EstimOpt.NVARA+10:EstimOpt.NVARA+9+EstimOpt.NVARH,8)];
c8 = c8(cellfun(@(x) ~isempty(x),c8));
c8 = c8(cellfun(@(x) isfinite(x),c8)); 
s8 = max([max(cellfun(@(x) floor(log10(max(abs(x)))), c8))+1,1])+prec+1;
c10 = [Results.R_out(5:EstimOpt.NVARA+4,10); Results.R_out(EstimOpt.NVARA+10:EstimOpt.NVARA+9+EstimOpt.NVARH,10)];
c10 = c10(cellfun(@(x) ~isempty(x),c10));
c10 = c10(cellfun(@(x) isfinite(x),c10)); 
s10 = max([max(cellfun(@(x) floor(log10(max(abs(x)))), c10 ))+1,1])+prec+1;

fprintf('\n%*s\n\n', (s1+s2+3+s4+prec+2+s*5 + s6+1+s8+3+s10+prec+2+s*4 + size(Results.R_out{1,1},2))/2,Results.R_out{1,1})
fprintf('%-*s%-s\n', s1+s2+3+s4+prec+2+s*5, Results.R_out{2,2}, Results.R_out{2,6})
fprintf('%-*s%*s%*s%*s%s%-*s%*s%*s%*s%*s\n', s1,Results.R_out{3,1}, s2+s,Results.R_out{3,2}, s4+3+s,Results.R_out{3,4}, prec+2+s,Results.R_out{3,5},blanks(2*s), s6,Results.R_out{3,6}, s7,Results.R_out{3,7}, s8+s,Results.R_out{3,8}, s10+3+s,Results.R_out{3,10}, s+prec+2,Results.R_out{3,11})
fprintf('%-*s%-*s%*.0f%*.*f%-3s%*.*f%*.*f\n', s1+s2+3+s4+prec+2+s*5,Results.R_out{4,1}, s6,Results.R_out{4,6}, s7,Results.R_out{4,7}, s8+s,prec,Results.R_out{4,8}, Results.R_out{4,9}, s10+s,prec,Results.R_out{4,10}, 2+prec+s,prec,Results.R_out{4,11})
for i = 1:EstimOpt.NVARA
    fprintf('%-*s%*.*f%-3s%*.*f%*.*f%s%-*s%*.0f%*.*f%-3s%*.*f%*.*f\n', s1,Results.R_out{4+i,1}, s2+s,prec, Results.R_out{4+i,2}, Results.R_out{4+i,3}, s4+s,prec,Results.R_out{4+i,4}, 2+prec+s,prec,Results.R_out{4+i,5}, blanks(2*s),s6,Results.R_out{4+i,6}, s7,Results.R_out{4+i,7}, s8+s,prec,Results.R_out{4+i,8}, Results.R_out{4+i,9}, s10+s,prec,Results.R_out{4+i,10}, 2+prec+s,prec,Results.R_out{4+i,11})
end
fprintf('\n%-s\n', Results.R_out{EstimOpt.NVARA+5,2})
fprintf('%-*s%*s%*s%*s\n', s1,Results.R_out{EstimOpt.NVARA+6,1}, s2+s,Results.R_out{EstimOpt.NVARA+6,2}, s4+3+s,Results.R_out{EstimOpt.NVARA+6,4}, prec+2+s,Results.R_out{EstimOpt.NVARA+6,5})
fprintf('%-*s%*.*f%-3s%*.*f%*.*f\n', s1,Results.R_out{EstimOpt.NVARA+7,1}, s2+s,prec, Results.R_out{EstimOpt.NVARA+7,2}, Results.R_out{EstimOpt.NVARA+7,3}, s4+s,prec,Results.R_out{EstimOpt.NVARA+7,4}, 2+prec+s,prec,Results.R_out{EstimOpt.NVARA+7,5})
if EstimOpt.NVARH > 0
    fprintf('\n%-*s%-s\n', s1+s2+3+s4+prec+2+s*5, Results.R_out{EstimOpt.NVARA+8,2}, Results.R_out{EstimOpt.NVARA+8,6})
    fprintf('%-*s%*s%*s%*s%s%-*s%*s%*s%*s%*s\n', s1,Results.R_out{EstimOpt.NVARA+9,1}, s2+s,Results.R_out{EstimOpt.NVARA+9,2}, s4+3+s,Results.R_out{EstimOpt.NVARA+9,4}, prec+2+s,Results.R_out{EstimOpt.NVARA+9,5},blanks(2*s), s6,Results.R_out{EstimOpt.NVARA+9,6}, s7,Results.R_out{EstimOpt.NVARA+9,7}, s8+s,Results.R_out{EstimOpt.NVARA+9,8}, s10+3+s,Results.R_out{EstimOpt.NVARA+9,10}, s+prec+2,Results.R_out{EstimOpt.NVARA+9,11})
    for i = 1:EstimOpt.NVARH
        fprintf('%-*s%-*s%*.0f%*.*f%-3s%*.*f%*.*f\n', s1+s2+3+s4+prec+2+s*5,Results.R_out{EstimOpt.NVARA+9+i,1},s6,Results.R_out{EstimOpt.NVARA+9+i,6}, s7,Results.R_out{EstimOpt.NVARA+9+i,7}, s8+s,prec,Results.R_out{EstimOpt.NVARA+9+i,8}, Results.R_out{EstimOpt.NVARA+9+i,9}, s10+s,prec,Results.R_out{EstimOpt.NVARA+9+i,10}, 2+prec+s,prec,Results.R_out{EstimOpt.NVARA+9+i,11})
    end
end

Results.EstimOpt = EstimOpt;
Results.OptimOpt = OptimOpt;


clocknote = clock;
tocnote = toc;
[~,DayName] = weekday(now,'long');

if EstimOpt.HessEstFix == 0
    covtxt = 'inverse of the Hessian returned by fminunc';
elseif EstimOpt.HessEstFix == 3
    covtxt = 'inverse of the numerical (observed) Hessian';
else
    covtxt = 'BHHH (outer product of the scores)';
end

disp(' ');
disp(['LL at convergence: ',num2str(Results.LL,'%8.4f')])
disp(['Covariance matrix: ',covtxt])
disp(' ')
disp(['Estimation completed on ' DayName ', ' num2str(clocknote(1)) '-' sprintf('%02.0f',clocknote(2)) '-' sprintf('%02.0f',clocknote(3)) ' at ' sprintf('%02.0f',clocknote(4)) ':' sprintf('%02.0f',clocknote(5)) ':' sprintf('%02.0f',clocknote(6))])
disp(['Estimation took ' num2str(tocnote) ' seconds ('  num2str(floor(tocnote/(60*60))) ' hours ' num2str(floor(rem(tocnote,60*60)/60)) ' minutes ' num2str(rem(tocnote,60)) ' seconds).']);
disp(' ');


%% optional results file


if isfield(EstimOpt,'OutputFile') && ~isempty(EstimOpt.OutputFile) % written only when asked for
    Results.OutputFile = '';
    Results.OutputLog = '';
    fname = char(EstimOpt.OutputFile);
    [~,~,fext] = fileparts(fname);
    if isempty(fext)
        fext = '.xlsx';
        fname = [fname fext];
    end
    if isempty(regexp(fname,'^([A-Za-z]:[\\/]|[\\/])','once')) % a name without a folder is relative to the current folder
        fname = fullfile(pwd,fname);
    end
    if ~isequal(EstimOpt.xlsOverwrite,1) && exist(fname,'file') == 2 % the first name that is free, as in Tools (writeResultsXlsx)
        disp(['The existing file is kept (EstimOpt.xlsOverwrite = 1 replaces it): ' fname])
        [fdir,fbase] = fileparts(fname);
        i = 1;
        while exist(fname,'file') == 2
            fname = fullfile(fdir,sprintf('%s(%d)%s',fbase,i,fext));
            i = i + 1;
        end
    end
    S_out = cell(9,size(Results.R_out,2));
    S_out(2:9,1) = {'LL at convergence';'LL of the linear model with a constant only';'1 - LL/LL0';'AICc/n';'n (observations)';'k (parameters)';'Covariance matrix';'Significance'};
    S_out(2:7,2) = num2cell(Results.stats([2 1 3 4 5 6]));
    S_out(8:9,2) = {covtxt;'*** p<0.01, ** p<0.05, * p<0.10'};
    try
        if any(strcmpi(fext,{'.xlsx','.xls','.xlsm','.xlsb'}))
            writecell([Results.R_out; S_out],fname,'WriteMode','overwritesheet');
        else
            writecell([Results.R_out; S_out],fname);
        end
        Results.OutputFile = fname;
    catch problem
        cprintf(rgb('DarkOrange'), 'WARNING: Results not written to %s (%s)\n', fname, problem.message)
    end
    % the last lines of the output say where the results are
    if exist('printOutputLinks','file') == 2 % Tools
        [Results.OutputFile,Results.OutputLog] = printOutputLinks(Results.OutputFile); % the path as it is printed
    else
        if isequal(get(0,'Diary'),'on')
            Results.OutputLog = get(0,'DiaryFile');
            if isempty(regexp(Results.OutputLog,'^([A-Za-z]:[\\/]|[\\/])','once'))
                Results.OutputLog = fullfile(pwd,Results.OutputLog);
                if exist(Results.OutputLog,'file') ~= 2 % the diary was started in another folder: its place is not known
                    Results.OutputLog = '';
                end
            end
        end
        if ~isempty(Results.OutputFile)
            fprintf('Results saved to: %s\n',Results.OutputFile);
        end
        if ~isempty(Results.OutputLog)
            fprintf('Screen output saved to: %s\n',Results.OutputLog);
        end
    end
end


function [b,f,g,gain,n] = BHHH_steps(INPUT,EstimOpt,b,n_max)
% BHHH steps from b (empty: from the linear model) to the maximum of the likelihood, at most n_max, made if the first one
% promises a gain in the log-likelihood, g'*inv(h)*g/2, of more than 0.001.
% f, g, gain - negative log-likelihood, its gradient and the promised gain at the b returned; n - number of steps
%
% Derivatives and steps are those of q (to_q, to_b): the parameters of the same model when each transformation is normalised to
% the value 0 and the slope 1 at the mean of its variable. In b, a transformation parameter and the coefficients are closely
% correlated, and at theta = 0 the column exp(theta*x) equals the constant: the coefficients of the two grow without limit on
% both sides of it, so that a search cannot pass from one sign of theta to the other. In q the likelihood is smooth there.
[M,const] = means(INPUT,EstimOpt);
if isempty(b)
    M.on = const;
    b = linear_model(INPUT,EstimOpt,M);
end

n = 0;
while 1
    f = sum(LL_obs(INPUT,EstimOpt,b));
    M.on = const;
    q = to_q(b,EstimOpt,M);
    if ~(abs(sum(LL_obs(INPUT,EstimOpt,to_b(q,EstimOpt,M))) - f) <= 1e-9*(1 + abs(f))) % theta = 0 or an overflow
        M.on = false; % no constant, or no q: the parameters as they are
        q = b;
    end
    LLfun = @(q) LL_obs(INPUT,EstimOpt,to_b(q,EstimOpt,M));
    LL = LLfun(q);
    j = zeros(numel(LL),numel(q));
    d2 = zeros(numel(q),1);
    e2 = zeros(numel(q),1);
    for i = 1:numel(q) % central differences: scores, second derivatives of f and the rounding error of these
        d = zeros(numel(q),1);
        d(i) = eps^(1/3)*max(abs(q(i)),1);
        LL_p = LLfun(q + d);
        LL_m = LLfun(q - d);
        j(:,i) = (LL_p - LL_m)/(2*d(i));
        d2(i) = sum((LL_p - LL) - (LL - LL_m))/d(i)^2;
        e2(i) = eps*sum(abs(LL(LL_p ~= LL | LL_m ~= LL)))/d(i)^2;
    end
    g = sum(j,1)';
    h = j'*j;
    % the scores of a parameter that only one observation identifies (a dummy with a single 1) vanish at the maximum, and h with
    % them: there the second derivative takes their place
    i = diag(h) < 0.01*d2 & d2 > 100*e2;
    h = h + diag(d2.*i);
    s = sqrt(diag(h));
    if any(s == 0) || ~all(isfinite([f; h(:)])) % a parameter without effect on the likelihood, or an overflow
        gain = NaN;
        break
    end
    % the same for a direction d that one observation dominates (the only member of the reference group of dummies, an outlier): h is
    % updated so that h*d is the observed change of the gradient along d (BFGS)
    C = pinv(h./(s*s'))./(s*s'); % scaled, so that the units of the variables do not matter
    h_u = h;
    for i = find(sum((j*C).*j,2) > 0.99)'
        d = C*j(i,:)';
        d = d*1e-4/max(abs(d)./max(abs(q),1));
        y = (sum(numdiff(LLfun,LL,q + d,true),1) - sum(numdiff(LLfun,LL,q - d,true),1))'/2;
        h_n = h_u - (h_u*d)*(h_u*d)'/(d'*h_u*d) + y*y'/(d'*y);
        if d'*y > 0 && all(diag(h_n) > 0) && all(isfinite(h_n(:)))
            h_u = h_n;
        end
    end
    s = sqrt(diag(h_u));
    step = -(pinv(h_u./(s*s'))*(g./s))./s;
    gain = -g'*step/2;
    if ~(gain >= 0) % rounding has spoilt the update
        step = -C*g;
        gain = -g'*step/2;
    end
    if n == n_max || ~(gain > 1e-6) || (n == 0 && ~(gain > 1e-3))
        break
    end
    a = 1;
    f_n = sum(LLfun(q + step));
    while isreal(f_n) && f_n < f && a < 1000 % a longer step, while the likelihood rises
        f_2 = sum(LLfun(q + 2*a*step));
        if ~(isreal(f_2) && f_2 < f_n)
            break
        end
        a = 2*a;
        f_n = f_2;
    end
    while ~(isreal(f_n) && f_n < f) && a > 1e-6 % a shorter step, until the likelihood rises
        a = a/2;
        f_n = sum(LLfun(q + a*step));
    end
    if ~(isreal(f_n) && f_n < f) || (a > 1 && f - f_n < min(1e-3,gain/2)) % no rise, or next to nothing in a flat direction
        break
    end
    b = to_b(q + a*step,EstimOpt,M);
    n = n + 1;
end
if n_max > 0 % the gradient in b
    [f,g] = LL_boxcox_MATlike(INPUT.Y,INPUT.Xa,INPUT.Xh,EstimOpt,struct('GradObj','on','Hessian','off','FinDiffType','central'),b);
end


function [h,h_inv,p] = observed_hessian(INPUT,EstimOpt,b,at_max)
% Hessian of the negative log-likelihood at the estimates b, and its inverse; p > 0 if it is not positive definite.
%
% At the maximum (at_max) it is calculated in the parameters q of BHHH_steps and carried over to b with the derivatives of b(q).
% Second derivatives with respect to b itself hold one term more: the gradient times the curvature of q(b). It is zero at the
% maximum, but the search ends a little before it, and when a transformed regressor varies little around its mean the curvature
% is so large that this term changed the standard errors by up to 90 percent without a sign, or left none at all.
M = means(INPUT,EstimOpt);
LLfun = @(b) sum(LL_obs(INPUT,EstimOpt,b));
f = LLfun(b);
q = to_q(b,EstimOpt,M);
if at_max && M.on && abs(LLfun(to_b(q,EstimOpt,M)) - f) <= 1e-9*(1 + abs(f)) % there is no q without a constant, at theta = 0 or after an overflow
    h_q = hessian(@(q) LLfun(to_b(q,EstimOpt,M)),q);
    [h_1,s] = unit_diagonal(h_q);
    [~,p] = chol(h_1);
    d = jacobianest(@(q) to_b(q,EstimOpt,M),q); % derivatives of b with respect to q
    h_inv = (d./s')*inv(h_1)*(d./s')';
    h = d'\h_q/d;
else
    h = hessian(@(b) LL_boxcox_MATlike(INPUT.Y,INPUT.Xa,INPUT.Xh,EstimOpt,struct('GradObj','off'),b),b);
    h_inv = inv(h);
    [~,p] = chol(unit_diagonal(h));
end


function [h,s] = unit_diagonal(h)
% scaled, so that the units of the variables do not matter
s = sqrt(abs(diag(h)));
h = h./(s*s');


function [M,const] = means(INPUT,EstimOpt)
% what to_q and to_b need: the means of the variables, and how to write the constant with the regressors that are not transformed
M.c = isnan(EstimOpt.TransStruct(2:EstimOpt.NVARA+1))'; % regressors that are not transformed
M.w = pinv(INPUT.Xa(:,M.c))*ones(size(INPUT.Xa,1),1); % INPUT.Xa(:,M.c)*M.w is the constant: one column of ones, or dummies
M.v = [mean(INPUT.Y,1),mean(INPUT.Xa,1),mean(INPUT.Xh,1)]';
const = max(abs(INPUT.Xa(:,M.c)*M.w - 1)) < 1e-8;
M.on = const;


function q = to_q(b,EstimOpt,M)
q = b;
if M.on
    K = EstimOpt.NVARA;
    [t,d,s] = at_mean(b,EstimOpt,M);
    q(1:K) = b(1:K).*d(2:end)/d(1);
    q(M.c) = q(M.c) + M.w*(b(1:K)'*t(2:end) - t(1))/d(1);
    q(end) = b(end) + s - log(d(1));
end


function b = to_b(q,EstimOpt,M)
b = q;
if M.on
    K = EstimOpt.NVARA;
    [t,d,s] = at_mean(q,EstimOpt,M); % the transformation parameters in q are those in b
    b(1:K) = q(1:K)*d(1)./d(2:end);
    b(M.c) = b(M.c) - M.w*(b(1:K)'*t(2:end) - t(1));
    b(end) = q(end) - s + log(d(1));
end


function b = linear_model(INPUT,EstimOpt,M)
% the linear regression as a point of the model: lambda = 1 (in the variance function: weighted least squares), exponential
% transformations with little curvature
K = EstimOpt.NVARA;
TS = EstimOpt.TransStruct;
r = [max(abs(INPUT.Y - M.v(1)),[],1),max(abs(INPUT.Xa - M.v(2:K+1)'),[],1),max(abs(INPUT.Xh - M.v(K+2:end)'),[],1)];
p = ones(size(TS));
p(TS < 0) = 0.1./r(TS < 0);
if TS(1) < 0
    p(1) = log(p(1));
end
p(TS < 0 & (1:numel(TS)) > K + 1) = 0; % variance function
z = find(TS(K+2:end) > 0);
v = prod(INPUT.Xh(:,z) - 1,2); % variance function with lambda = 1
q = regress(INPUT.Y./v,INPUT.Xa./v);
s = 0.5*log(mean(((INPUT.Y - INPUT.Xa*q)./v).^2)) + sum(log(M.v(K+1+z) - 1));
if M.on
    q(M.c) = q(M.c) + M.w*(M.v(2:K+1)'*(q.*~M.c) - M.v(1)*~isnan(TS(1)));
end
b = to_b([q; p(EstimOpt.TransActive == 1)'; s],EstimOpt,M);


function [t,d,s] = at_mean(b,EstimOpt,M)
% at the means of the variables: value t and slope d of the transformations of Y and of the regressors (0 and 1 if there is
% none), and s, the logarithm of the variance function
b = full_b(b,EstimOpt);
p = b(EstimOpt.NVARA+1:end-1);
TS = EstimOpt.TransStruct';
i = TS < 0 & TS == TS(1) & (1:numel(TS))' <= EstimOpt.NVARA + 1;
p(i) = exp(p(i)); % exponential transformation of Y, and of the regressors that share its parameter
t = zeros(size(p));
d = ones(size(p));
i = TS > 0;
t(i) = (M.v(i).^p(i) - 1)./p(i);
d(i) = M.v(i).^(p(i) - 1);
i = i & p == 0;
t(i) = log(M.v(i));
i = TS < 0;
t(i) = exp(p(i).*M.v(i));
d(i) = p(i).*t(i);
s = sum(log(t(EstimOpt.NVARA+2:end)));
t = t(1:EstimOpt.NVARA+1);
d = d(1:EstimOpt.NVARA+1);


function b_full = full_b(b,EstimOpt)
% one position for the transformation parameter of Y, of each regressor and of each variance variable (see LL_boxcox_MATlike)
act = EstimOpt.TransActive(EstimOpt.TransActive0 == 1) == 1;
p = zeros(numel(act),1);
p(~act) = EstimOpt.NotActive;
p(act) = b(EstimOpt.NVARA+1:end-1);
b_full = NaN(2*EstimOpt.NVARA + EstimOpt.NVARH + 2,1);
b_full([1:EstimOpt.NVARA,end]) = b([1:EstimOpt.NVARA,end]);
b_full(EstimOpt.NVARA + find(~isnan(EstimOpt.TransStruct))) = p(EstimOpt.TransStructX);


function LL = LL_obs(INPUT,EstimOpt,b)
% negative log-likelihood of each observation at the estimated parameters b
b = full_b(b,EstimOpt);
LL = LL_boxcox(INPUT.Y,INPUT.Xa,INPUT.Xh,EstimOpt,b);
if EstimOpt.TransStruct(1) < 0 && EstimOpt.TransActive(1) == 1 && exp(b(EstimOpt.NVARA+1))*max(abs(INPUT.Y - mean(INPUT.Y))) < 1e-5
    LL(:) = Inf; % exp(alpha*Y) is linear in Y: the log-likelihood has reached its limit for alpha -> 0, only rounding is left
end
