function nmf_backend(work, method, toolbox, mode)
v = load(fullfile(work, 'input.mat'));
if ~isempty(toolbox), addpath(toolbox); end
maxNumCompThreads(v.threads);
rng(v.seed, 'twister');
set(groot, 'DefaultFigureVisible', 'off');
n = v.rows(:); N = length(n); K = v.rankGiven; m = size(v.X, 2);
timer = tic;
if strcmp(method, 'MCR-ALS')
    if strcmp(mode, 'native')
        pause('off');
        % Tauler's pure-variable routine selects ion channels; the GUI uses 10%.
        evalc('[profiles,~] = pure(v.X, K, 10);');
        initial = profiles';
        close all force
    elseif isfield(v, 'S0')
        initial = v.S0;
    else
        initial = v.H0;
    end
    o.iniesta = initial;
    o.nexp = N;
    o.multi = struct('matc',N,'matr',1,'isp',ones(N,K),'nrinic',cumsum(n)'-n'+1,...
        'nrfin',cumsum(n)','nrsol',n','ncinic',1,'ncfin',m);
    o.nonegC = struct('noneg',1,'ialg',2,'ncneg',K,'cneg',ones(N,K));
    o.nonegS = struct('noneg',1,'ialgs',2,'nspneg',K,'spneg',ones(K,1));
    o.trilin.appTril=0; o.closure=struct('closure',0,'inorm',0);
    o.cselcC.cselcon=0; o.sselcS.sselcon=0; o.kinetic.appKinetic=0;
    o.correlation=struct('appCorrelation',0,'checkSNorm',0); o.unimodS.unimodal=0;
    o.unimodC=struct('unimodal',v.unimodal,'spmod',ones(N,K),'rmod',1,'cmod',1);
    o.opt=struct('nit',v.iterations,'tolsigma',v.tolerance,'gr','n');
    for f={'out_conc','out_spec','out_res','out_std','out_area','out_rat'}
        o.out.(f{1})='';
    end
    u.data=v.X; u.alsOptions=o;
    assignin('base','mcr_als',u);
    initSec=toc(timer); timer=tic;
    run_mcr();
    result=evalin('base','mcr_als.alsOptions.resultats');
    H=result.optim_concs; S=result.optim_specs; iter=result.total_niter;
else
    T=permute(reshape(v.X,n(1),N,m),[3 1 2]);
    if strcmp(mode,'native')
        % The no-start branch prompts for K, then initializes these three arrays.
        A=rand(m,K); C=rand(n(1),K); D=rand(N,K);
    else
        hg=permute(reshape(v.H0,n(1),N,K),[1 3 2]);
        if ~isfield(v,'S0')
            v.S0=max(0,pinv(v.H0)*v.X);
        end
        aNorm=max(vecnorm(v.S0'),eps); A=v.S0'./aNorm;
        if strcmp(method,'CP')
            C=zeros(n(1),K); D=zeros(N,K);
            for j=1:K
                [u,s,w]=svd(reshape(hg(:,j,:),n(1),N),'econ');
                C(:,j)=abs(u(:,1)); D(:,j)=s(1,1)*abs(w(:,1))*aNorm(j);
            end
        else
            pooled=sum(hg,3); pooled=pooled./max(vecnorm(pooled),eps);
            C=cell(1,N); D=zeros(N,K);
            for i=1:N
                h=hg(:,:,i); hn=vecnorm(h);
                C{i}=h./max(hn,eps); C{i}(:,hn==0)=pooled(:,hn==0);
                D(i,:)=hn.*aNorm;
            end
            D=max(D,max(D,[],1)*1e-7);
        end
    end
    initSec=toc(timer); timer=tic;
    if strcmp(method,'CP')
        [A,C,D,iter] = nmf_cp(T,A,C,D,v.iterations);
        C=repmat({C},1,N);
    else
        if v.weak
            opts=struct('cstr',{{'NN','NN','NN'}},'increase',1,'mu_lvl',.01,'max_mu',1e12);
            [A,C,D,~,~,~,err]=Parafac2_flex(T,v.iterations,A,C,D,opts);
        else
            [A,C,D,~,~,~,err]=Parafac2_flex(T,v.iterations,A,C,D);
        end
        % The returned history is sampled at internal iteration intervals.
        iter=NaN;
    end
    S=A'; H=zeros(sum(n),K);
    for i=1:N
        H((i-1)*n(1)+(1:n(1)),:)=C{i}.*D(i,:);
    end
end
sec=toc(timer);
assert(isequal(size(H),[sum(n),K]) && isequal(size(S),[K,m]));
assert(all(isfinite(H(:))) && all(isfinite(S(:))));
save(fullfile(work,'fit.mat'),'S','H','iter','sec','initSec','-v6');
end

function run_mcr()
try
    evalc('alsOptimization');
catch problem
    % The toolbox saves the numerical result before opening its final GUI.
    if ~any(strcmp({problem.stack.name},'als_res')) || ...
       ~evalin('base','isfield(mcr_als.alsOptions.resultats,''optim_specs'')')
        rethrow(problem);
    end
end
end
