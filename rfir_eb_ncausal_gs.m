function  [M, estinfo] = rfir_eb_ncausal_gs(varargin)
%new_rfir	Construct an FIR model using regularization method.
%
%   
%   
%   rfir_eb_ncausal_gs(data,[le, ri],kernel,{'hp',hp_i}
%
%   
%   where:
%       data : the estimation data as an IDDATA. Use IDDATA object for
%       input-output time domain signals. Note input-ouput is a non-causal
%       system. The sample size should be larger than le+ri. 
%       le,ri : are the order non-causal FIR model
%       kernel: is the choice of kernel: 
%       hp_i: is used to set the initial point in multistart. This is used
%       to reduce the local minimum, i.e., ensure that the optimal solution in the special kernel is used
%       as the initial solution in the general kernel. 
%   
%       kernels are supported:
%            CS: qubic spline kernel SE: squared exponential kernel SS:
%            stable spline kernel HF: high frequency stable spline kernel
%            DI: diagonal kernel TC: tuned and correlated kernel DC:
%            diagonal and correlated kernel
%       kernel can be a char (e.g., kernel = 'DC'), which assumes all FIR
%       models use the same kernel. kernel can also be a Ny by Nu cell
%       array, through which the kernels of each FIR model can be set
%       individually. More information about the structure of the
%       regularization matrix and the regulariation method can be found in
%       literature.
%
%  Author: Xiaozhu Fang Tianshi Chen

narginchk(4,4); % data, [nb nk], kernel, hp_i

% front matter decomopse the inputs and check applicability
for j = 1:length(varargin)
    if isa(varargin{j},'iddata')
        data = varargin{j};
    else if isscalar(varargin{j}) || isnumeric(varargin{j})
            nbnk = varargin{j};
    else if ischar(varargin{j})
            kernel = upper(varargin{j});
    else if iscell(varargin{j})
            tmp = varargin{j};
            hp_i = tmp{2};
    end
    end
    end
    end
end

if realdata(data)
    [Nd, Ny, Nu, Ne] = size(data);
    dom = pvget(data,'Domain');
else
    error('Error in the data: only real-valued signals supported.');
end

if isscalar(nbnk)
    le = nbnk*ones(Ny,Nu); ri = ones(Ny,Nu);
end

if isnumeric(nbnk) && ~isscalar(nbnk)
    if isequal(size(nbnk),[1 2])
        le = nbnk(1)*ones(Ny,Nu); ri = nbnk(2)*ones(Ny,Nu);
    else if isequal(size(nbnk),[Ny Nu])
            le = nbnk; ri = ones(Ny,Nu);
    else
        error('Error in the order (nb) and delay (nk) parameter matrix: Dimension mismatch with that of the MIMO system.')
    end
    end
end

if iscell(nbnk)
    if isequal(size(nbnk{1}),[Ny Nu]) && isequal(size(nbnk{2}),[Ny Nu])
        le = nbnk{1}; ri = nbnk{2};
    else
        error('Error in the order (nb) and delay (nk) parameter matrix: Dimension mismatch with that of the MIMO system.')
    end
end

if ischar(kernel)
    tmp = kernel;
    kernel = cell(Ny,Nu);
    for i = 1:Nu
        for j = 1:Ny
            kernel{j,i} = tmp;
        end
    end
else if iscell(kernel)
        if ~isequal(size(kernel),[Ny Nu])
            error('Error in the kernel allocation matrix: Dimension mismatch with that of the MIMO system.')
        end
end
end

indth = zeros(Ny,Nu+1);
for j = 1:Ny
    ind = cumsum(le(j,:)+1+ri(j,:));  % ind: index of the estimated FIR parameters for each of Nu blocks
    indth(j,:) = [le ri];

    for i = 1:Nu
        if ~strcmp(kernel{j,i},{'NCSI-FOPLUS','NCSI-DC','NCSI-TC','NCSI-FO','NCSI-FOEQ','NCSI-FO1','NCSI-FO2','NCDB-TC','NCDB-TCEQ','NCDB-DC','NCDB-DCEQ','NC-TC','R1','ADDU'})
            error(['Error in output channel No.' num2str(j) ': No such kernel ' kernel{j,i} ' supported.']);
        end
    end
end



% main body

th = cell(Ny,1);
hp = cell(Ny,1);
dof = cell(Ny,1);

hpini = cell(Ny,1);
obj = zeros(Ny,1);
exflg = zeros(Ny,1);
sigma = zeros(Ny,1);
indhp = zeros(Ny,Nu+1);
% gradient = cell(Ny,1); hessian = cell(Ny,1); otpt = cell(Ny,1);
condNb = zeros(Ny,1);

% alg = {'trust-region-reflective','active-set', 'interior-point','sqp'};
% options =
% optimset('GradObj','on','Hessian','on','Hessian','user-supplied','Algorithm',alg{1},'Display','off');

for j = 1:Ny
    z = data(:,j,:);
    [hpini{j}, Rt, Ney, sigma(j), indhp(j,:),lb,ub, c_sign] = ini_rfir_miso(z,le(j,:),ri(j,:),kernel(j,:),hp_i);
    ff = @(x)nglglklhd_simp(x,Rt, Ney, kernel(j,:),sigma(j),indth(j,:), indhp(j,:),lb,ub, c_sign);
    options = optimset('MaxFunEvals',10000, 'MaxIter',10000);
    [hp{j}, obj(j), exflg(j)] = fminsearch(ff,hpini{j},options);
    %      ff = @(x)nglglklhd_simp(x,Rt, Ney,
    %      kernel(j,:),sigma(j),indth(j,:), indhp(j,:)); [hp{j} obj(j)
    %      exflg(j) otpt{j}] = fminsearch(ff,hpini{j});
    [~, condNb(j), th{j}, dof{j}] = nglglklhd_simp(hp{j},Rt, Ney, kernel(j,:),sigma(j),indth(j,:), indhp(j,:),lb,ub, c_sign);
end



% output the estimated model and associated structure information
if Ny == 1
    M =  idpoly();
else
    M = idarx();
end

for j = 1:Ny

    thtmp = th{j};
    mtmp = idpoly();

    for i = 1:Nu
        md = idpoly(1,[ thtmp(1:indth(j,i)+1+indth(j,i+1))']);
        mtmp = [mtmp md];
    end

    mtmp.NoiseVariance =  sigma(j);
    estinfo = mtmp.estimationinfo;
    estinfo.Status =  ['estimated ' 'model'];
    estinfo.Method =  'new_rfir';
    estinfo.DataLength =  Nd;
    estinfo.DataDomain =  'Time';
    estinfo.InitialState ='Zero';
    estinfo.IniHyperparameter = [hpini{j}' c_sign];
    estinfo.Hyperparameter = [hp{j}' c_sign];
    estinfo.Hyperpartition = indhp(j,:)';
    estinfo.Kernel = [kernel{j,:}];
    %     estinfo.Optimizationinfo = struct('Minimizer','fmincon',
    %     'options', options, 'Gradient',gradient{j},'Hessian',
    %     hessian{j},'Exitflag', exflg(j),'Optinfo', otpt{j});
    estinfo.obj = obj(j);
    estinfo.cond =  condNb;
    estinfo.dof =  dof{j};
    try
        mtmp.est = estinfo;
    catch
    end
    if Ny == 1
        M = mtmp;
    else
        if j == 1
            M = idarx(mtmp);
        else
            M = [M;idarx(mtmp)];
        end
    end
end

function [hpini, Rt, Ney, sigma, ind2, lb, ub, c_sign] = ini_rfir_miso(z,nb,nk,kernel,hp_i,options)

Nu = size(z,3);

% construct the regression matrix Phi for sys-id
[Rt, Ney, sigma] = qrfactor_Phi(z,nb,nk);

% Initialize the prior hyperparameter
ind2 = zeros(1,Nu);
hpini = [];
lb = [];
ub = [];
tol = sqrt(eps);
for ni = 1:Nu
    % c_sign is used to record the sign of c_c c_a for NCSI kernels
    c_sign=1;
    if sum(strcmp(kernel{ni},{ 'NCSI-DC'}))
        lbi = [tol tol -inf -inf -inf  -1+tol -1+tol]';
        ubi = [1-tol 1-tol  inf inf inf  1-tol 1-tol]';
        lbga = [tol tol -5 -5 -5  -1+tol -1+tol]';
        ubga = [1-tol 1-tol  5 5 5  1-tol 1-tol]';
        ini=[sqrt(hp_i(1)); sqrt(hp_i(2)); hp_i(3:5); sqrt(hp_i(1)) ;sqrt(hp_i(2)) ;hp_i(end)];
        for ind_ini=[1 2 6 7]% note sqrt() must be non-negative 
        if ini(ind_ini)>1-tol 
            ini(ind_ini)=1-tol;
        end
        if ini(ind_ini)< tol 
            ini(ind_ini)=tol;
        end
        end
    end
    if sum(strcmp(kernel{ni},{ 'NCDB-DC', 'NCDB-DCEQ'}))
        lbi = [tol tol  -inf -inf -inf  -1+tol -1+tol]';
        ubi = [1-tol 1-tol   inf  inf  inf  1-tol 1-tol]';
        lbga = [tol tol -5  -5 -5 -1+tol -1+tol]';
        ubga = [1-tol 1-tol  5  5 5 1-tol 1-tol]';
        ini=[sqrt(hp_i(1)); sqrt(hp_i(2)); hp_i(3);hp_i(3);hp_i(3); sqrt(hp_i(1)) ;sqrt(hp_i(2)) ;hp_i(end)];
        for ind_ini=[1 2 6 7]% note sqrt() must be non-negative 
        if ini(ind_ini)>1-tol 
            ini(ind_ini)=1-tol;
        end
        if ini(ind_ini)< tol 
            ini(ind_ini)=tol;
        end
        end
    end

    if sum(strcmp(kernel{ni}, {'NC-TC'}))
        lbi = [tol tol -inf ]';
        ubi = [1-tol 1-tol inf ]';
        lbga = [tol tol -5 ]';
        ubga = [1-tol 1-tol 5]';
        ini= rand(length(lbi)+1,1);
    end
    if sum(strcmp(kernel{ni},{ 'NCSI-TC','R1'}))
        lbi = [tol tol -inf -inf -inf ]';
        ubi = [1-tol 1-tol  inf inf inf ]';
        lbga = [tol tol -5 -5 -5 ]';
        ubga = [1-tol 1-tol  5 5 5 ]';
        ini= rand(length(lbi)+1,1);
    end
    if sum(strcmp(kernel{ni},{'NCDB-TC','NCDB-TCEQ'}))
        lbi = [tol tol -inf ]';
        ubi = [1-tol 1-tol  inf  ]';
        lbga = [tol tol -5  ]';
        ubga = [1-tol 1-tol  5 ]';
        ini= rand(length(lbi)+1,1);
    end
    if sum(strcmp(kernel{ni},{'ADDU'}))
 lbi = [-1+tol -1+tol -inf -inf -inf tol tol  -inf -inf -inf]';
        ubi = [1-tol 1-tol  inf inf inf 1-tol 1-tol inf inf inf]';
        lbga = [-1+tol -1+tol -5 -5 -5 tol tol -5 -5 -5]';
        ubga = [1-tol 1-tol  5 5 5 1-tol 1-tol 3 3 3]';
        ini= rand(length(lbi)+1,1);
    end

    if sum(strcmp(kernel{ni}, {'NCSI-FOPLUS','NCSI-FO','NCSI-FOEQ'}))
        lbi = [-1+tol -1+tol -inf -inf -inf tol tol  -inf -inf ]';
        ubi = [1-tol 1-tol  inf inf inf 1-tol 1-tol inf inf]';
        lbga = [-1+tol -1+tol -5 -5 -5 tol tol -5 -5 ]';
        ubga = [1-tol 1-tol  5 5 5 1-tol 1-tol 3 3]';
        ini=[hp_i(1)*hp_i(6);hp_i(2)*hp_i(7);hp_i(3:5); hp_i(1);hp_i(2); log(sqrt(1-hp_i(6)^2)); log(sqrt(1-hp_i(7)^2)) ;hp_i(end)];
        for ind_ini=[1 2]
        if ini(ind_ini)>1-tol 
            ini(ind_ini)=1-tol;
        end
        if ini(ind_ini)< -1+tol 
            ini(ind_ini)=-1+tol;
        end
        end
        for ind_ini=[6 7]
        if ini(ind_ini)>1-tol 
            ini(ind_ini)=1-tol;
        end
        if ini(ind_ini)< tol 
            ini(ind_ini)=tol;
        end
        end
    end
   
    if Nu == 1
        Rti = Rt;
    else
        Rti = qrfactor_Phi(z(:,:,ni),nb(ni),nk(ni));
    end

    ratio=3; % this ratio decide how many mutistart
     ini(end)= ini(end)+ 0.0001;% this avoid the numerical issue of c_sign
    warning('off', 'MATLAB:nearlySingularMatrix');
    warning('off','MATLAB:singularMatrix')
    if sum(strcmp(kernel{ni}, {'NCSI-FOPLUS','NCSI-FO','NCSI-DC','NCSI-TC','NCSI-FOEQ','NCSI-FO2','R1','ADDU'})) % c_sign works for these kernels due to off-diagonal blocks
      fff =@(x) nglglklhd_simp(x(1:length(lbi)),Rti,Ney,kernel(ni),sigma,[nb(ni), nk(ni)], [0 length(lbi)],lbi,ubi,x(end));
        ms = MultiStart('FunctionTolerance',1e-6,'UseParallel',false,'StartPointsToRun','bounds-ineqs');
        ms.StartPointsToRun='all';
        ms.Display='iter';
        problem = createOptimProblem('fmincon','x0',ini, 'objective',fff,'lb',[lbga;0.99],'ub',[ubga;4.99]);
        [hptmp_c ,obj_tmp]= run(ms,problem,ratio*length(lbi));
        obj_ini=fff(ini);
        if obj_tmp<=obj_ini
            hptmp=hptmp_c(1:length(lbi));
            c_sign = hptmp_c(end);
        else
            hptmp=ini(1:length(lbi));
            c_sign = ini(end);
        end
    end
    if sum(strcmp(kernel{ni}, {'NCDB-DC','NCDB-DCEQ','NCDB-TCEQ' ,'NCDB-TC','NC-TC'})) % c_sign is useless for these kernels
        fff =@(x) nglglklhd_simp(x,Rti,Ney,kernel(ni),sigma,[nb(ni), nk(ni)], [0 length(lbi)],lbi,ubi,1);
        ms = MultiStart('FunctionTolerance',1e-6,'UseParallel',false);
        ms.StartPointsToRun='all';
        ms.Display='iter';
        problem = createOptimProblem('fmincon','x0',ini(1:end-1), 'objective',fff,'lb',lbga,'ub',ubga);
        [hptmp_c ,obj_tmp]  = run(ms,problem,ratio*length(lbi));
        obj_ini=fff(ini);
        if obj_tmp<=obj_ini
            hptmp=hptmp_c(1:length(lbi));
            c_sign = 1;
        else
            hptmp=ini(1:length(lbi));
            c_sign = 1;
        end
    end

    hpini = [hpini; hptmp];
    lb = [lb; lbi];
    ub = [ub; ubi];
    ind2(ni) = length(hptmp);
end
ind2 = cumsum(ind2); ind2=[0 ind2];

function [Rt, Ney, sigma] = qrfactor_Phi(z,le,ri)

[Nd, ~, Nu, Ne] = size(z);
ind = cumsum(le+1+ri); ind = [0 ind]; % index of the estimated FIR parameters for each of Nu blocks
Nth = ind(end);
Rt = zeros(0,Nth+1);


    y = pvget(z,'OutputData');
    u = pvget(z,'InputData');

    Ney = sum(Nd-max(le)-max(ri));
    yt = zeros(Ney,1);
    Phi = zeros(Nth,Ney);
    nt = cumsum(Nd-max(le)-max(ri)); nt = [0 nt];

    for ni = 1:Nu
        for ne = 1:Ne
            for nj = 1:Nd(ne)-max(le)-max(ri)
                Phi(ind(ni)+1:ind(ni+1),nj+nt(ne)) = flipud(u{ne}(nj+max(le)-le(ni):(nj+max(le)+ri(ni)),ni));
            end
        end
    end

    for ne = 1:Ne
        yt(nt(ne)+1:nt(ne+1)) = y{ne}(max(ri)+1:max(ri)+Ney);
    end

    % Calculate the QR factor of Phi and yt
    Rt = triu(qr([Phi' yt]));
    try
        Rt = Rt(1:Nth+1,:);
    catch
        Rt = [Phi' yt];
    end



% Calculate the variance of the measurement noise

if Ney > Nth && cond((Rt(:,1:Nth)'*Rt(:,1:Nth)))<1e+12
    X = (Rt(:,1:Nth)'*Rt(:,1:Nth))\Rt(:,1:Nth)'*Rt(:,end);
    sigma = sum((Rt(:,end)-Rt(:,1:Nth)*X).^2)/(Ney-Nth);

else
    Nrdth = floor(min(0.8*Ney,Nth)/Nu);
    rdthind = [];
    for ni = 1:Nu
        rdthind = [rdthind ind(ni)+1:ind(ni)+min(le(ni)+1+ri(ni),Nrdth)];
    end
    Nrdy = 0;
    X = (Rt(Nrdy+1:end,rdthind)'*Rt(Nrdy+1:end,rdthind))\Rt(Nrdy+1:end,rdthind)'*Rt(Nrdy+1:end,end);
    sigma = sum((Rt(Nrdy+1:end,end)-Rt(Nrdy+1:end,rdthind)*X).^2)/(Ney-Nrdy-length(rdthind));
end

function [obj, condNb, xest, dof] = nglglklhd_simp(hp,Rt,Ney, kernel,sigma,ind,ind2,lb,ub, c_sign)

warning('off', 'MATLAB:nearlySingularMatrix');

Nth = size(Rt,2) -1;
Nu = size(kernel,2);
P_chol = zeros(Nth,Nth);


chol_flag = 1;
cond_flag = 1;
ini_flag = 1;

for di = 1:Nu

    hyper = hp(ind2(di)+1:ind2(di+1));
    nPi = 1+ind(di+1)+ind(di);
    Pi = zeros(nPi,nPi);
    lbi = lb(ind2(di)+1:ind2(di+1));
    ubi = ub(ind2(di)+1:ind2(di+1));
    ini_flag_di = sum(hyper<=ubi) + sum(hyper>=lbi);
    if ini_flag_di ~= 2*length(hyper)
        ini_flag = 0;
        break;
    end

    % adjust the sign of c_s c_u c_0.
    sign_u= sign(2.5-c_sign);
    sign_s= sign(abs(2.5-c_sign)-1);
    c_c=sign_s*sqrt(exp(hyper(3)));
    c_0=sqrt(exp(hyper(3)));
    c_a=sign_u*sqrt(exp(hyper(3)));

    switch kernel{di}
        % all hyperparameters defined below are consistent with the notations in the jounral paper 
                case {'NCSI-FOEQ'}
            a_c= hyper(1);
            a_a= hyper(1);
            sqrt_lambda_c= hyper(6);
            sqrt_lambda_a= hyper(7);
            sigma_c= exp(hyper(8));
            sigma_a= exp(hyper(9));
            c_c=sign_s*sqrt(exp(hyper(3)));
            c_0=sqrt(exp(hyper(4)));
            c_a=sign_u*sqrt(exp(hyper(5)));
            Pi1 = tc_kernel_SI_bs([a_c;a_a;c_c;c_0;c_a;sqrt_lambda_c;sigma_c],ind(di),ind(di+1));
            Pi2 = tc_kernel_SI_bs([a_a;a_c;c_a;c_0;c_c;sqrt_lambda_a;sigma_a],ind(di),ind(di+1));
            Pi0 = tc_kernel_SI_delta([a_c;a_a;c_c;c_0;c_a],ind(di),ind(di+1),1);
            Pi =Pi0+Pi1+flip(flip(Pi2,1),2);
  case {'NCSI-FOPLUS'}
            a_c= hyper(1);
            a_a= hyper(2);
            sqrt_lambda_c= hyper(6);
            sqrt_lambda_a= hyper(7);
            sigma_c= exp(hyper(8));
            sigma_a= exp(hyper(9));
            c_c=sign_s*sqrt(exp(hyper(3)));
            c_0=sqrt(exp(hyper(4)));
            c_a=sign_u*sqrt(exp(hyper(5)));
            Pi1 = tc_kernel_SI_bs([a_c;a_a;c_c;c_0;c_a;sqrt_lambda_c;sigma_c],ind(di),ind(di+1));
            Pi2 = tc_kernel_SI_bs([a_a;a_c;c_a;c_0;c_c;sqrt_lambda_a;sigma_a],ind(di),ind(di+1));
            Pi0 = tc_kernel_SI_delta([a_c;a_a;c_c;c_0;c_a],ind(di),ind(di+1),1);
            Pi =2*Pi0+Pi1+flip(flip(Pi2,1),2);

        case {'NCSI-FO'}
            a_c= hyper(1);
            a_a= hyper(2);
            sqrt_lambda_c= hyper(6);
            sqrt_lambda_a= hyper(7);
            sigma_c= exp(hyper(8));
            sigma_a= exp(hyper(9));
            c_c=sign_s*sqrt(exp(hyper(3)));
            c_0=sqrt(exp(hyper(4)));
            c_a=sign_u*sqrt(exp(hyper(5)));
            Pi1 = tc_kernel_SI_bs([a_c;a_a;c_c;c_0;c_a;sqrt_lambda_c;sigma_c],ind(di),ind(di+1));
            Pi2 = tc_kernel_SI_bs([a_a;a_c;c_a;c_0;c_c;sqrt_lambda_a;sigma_a],ind(di),ind(di+1));
            Pi0 = tc_kernel_SI_delta([a_c;a_a;c_c;c_0;c_a],ind(di),ind(di+1),1);
            Pi =Pi0+Pi1+flip(flip(Pi2,1),2);
        case {'NCSI-DC'}
            rho_c= hyper(6);
            rho_a= hyper(7);
            sqrt_lambda_c= hyper(1);
            sqrt_lambda_a= hyper(2);
            c_c=sign_s*sqrt(exp(hyper(3)));
            c_0=sqrt(exp(hyper(4)));
            c_a=sign_u*sqrt(exp(hyper(5)));
            Pi1 = tc_kernel_SI_bs([rho_c*sqrt_lambda_c;rho_a*sqrt_lambda_a;c_c;c_0;c_a;sqrt_lambda_c;sqrt(1-rho_c^2)],ind(di),ind(di+1));
            Pi2 = tc_kernel_SI_bs([rho_a*sqrt_lambda_a;rho_c*sqrt_lambda_c;c_a;c_0;c_c;sqrt_lambda_a;sqrt(1-rho_a^2)],ind(di),ind(di+1));
            Pi0 = tc_kernel_SI_delta([rho_c*sqrt_lambda_c;rho_a*sqrt_lambda_a;c_c;c_0;c_a],ind(di),ind(di+1),1);
            Pi =Pi0+Pi1+flip(flip(Pi2,1),2);
        case {'NCSI-TC'}
            lambda_c= hyper(1);
            lambda_a= hyper(2);
            c_c=sign_s*sqrt(exp(hyper(3)));
            c_0=sqrt(exp(hyper(4)));
            c_a=sign_u*sqrt(exp(hyper(5)));
            Pi1 = tc_kernel_SI_bs([lambda_c;lambda_a;c_c;c_0;c_a;sqrt(lambda_c);sqrt(1-lambda_c)],ind(di),ind(di+1));
            Pi2 = tc_kernel_SI_bs([lambda_a;lambda_c;c_a;c_0;c_c;sqrt(lambda_a);sqrt(1-lambda_a)],ind(di),ind(di+1));
            Pi0=tc_kernel_SI_delta([lambda_c;lambda_a;c_c;c_0;c_a],ind(di),ind(di+1),1);
            Pi =Pi0+Pi1+flip(flip(Pi2,1),2);
           case {'R1'}
            lambda_c= hyper(1);
            lambda_a= hyper(2);
            c_c=sign_s*sqrt(exp(hyper(3)));
            c_0=sqrt(exp(hyper(4)));
            c_a=sign_u*sqrt(exp(hyper(5)));
            Pi0=tc_kernel_SI_delta([lambda_c;lambda_a;c_c;c_0;c_a],ind(di),ind(di+1),1);
            Pi =Pi0+ eps*eye(nPi);
            case {'ADDU'}
            a_c= hyper(1);
            a_a= hyper(2);
            sqrt_lambda_c= hyper(6);
            sqrt_lambda_a= hyper(7);
            sigma_c= exp(hyper(8));
            sigma_a= exp(hyper(9));
            sigma_0= exp(hyper(10));
            c_c=sign_s*sqrt(exp(hyper(3)));
            c_0=sqrt(exp(hyper(4)));
            c_a=sign_u*sqrt(exp(hyper(5)));
                 Pi0 = tc_kernel_SI_delta([a_c;a_a;c_c;c_0;c_a],ind(di),ind(di+1),1);
       Pi =Pi0+ diag([flip(sigma_a*sqrt_lambda_a.^(1:ind(di))), sigma_0,sigma_c*sqrt_lambda_c.^(1:ind(di+1)) ].^2);        
        
        case {'NCDB-TC'}
            lambda_c= hyper(1);
            lambda_a= hyper(2);
            Pi = tc_kernel_DIB_TC([ lambda_c;lambda_a;c_c;c_0;c_a],ind(di),ind(di+1),0);
        case {'NCDB-TCEQ'}
            lambda_c= hyper(1);
            lambda_a= hyper(1);
            Pi = tc_kernel_DIB_TC([ lambda_c;lambda_a;c_c;c_0;c_a],ind(di),ind(di+1),0);
                  case {'NCDB-DCEQ'}
            rho_c= hyper(6);
            rho_a= hyper(7);
            sqrt_lambda_c= hyper(1);
            sqrt_lambda_a= hyper(1);

            c_c=sign_s*sqrt(exp(hyper(3)));
            c_0=sqrt(exp(hyper(4)));
            c_a=sign_u*sqrt(exp(hyper(5)));
            Pi = tc_kernel_DIB_DC([sqrt_lambda_c;sqrt_lambda_a;c_c;c_0;c_a;rho_c;rho_a],ind(di),ind(di+1),0);


        case {'NCDB-DC'}
            rho_c= hyper(6);
            rho_a= hyper(7);
            sqrt_lambda_c= hyper(1);
            sqrt_lambda_a= hyper(2);

            c_c=sign_s*sqrt(exp(hyper(3)));
            c_0=sqrt(exp(hyper(4)));
            c_a=sign_u*sqrt(exp(hyper(5)));
            Pi = tc_kernel_DIB_DC([sqrt_lambda_c;sqrt_lambda_a;c_c;c_0;c_a;rho_c;rho_a],ind(di),ind(di+1),0);
        case 'NC-TC'
            lambda_c= hyper(1);
            lambda_a= hyper(2);
            Pi = tc_kernel_blanken([lambda_c;lambda_a;c_c;c_0;c_a],ind(di),ind(di+1));
    end
    if sum(sum(isnan(Pi)))
        fprintf('nan exists in the kernel');
    end

   try
       if cond(Pi) > 1e+150
           cond_flag = 0;
       end
        U = chol(Pi)';
   catch
%         chol_flag = 0;% we add c hyperparameter in the kernel
        try
            U=chol(Pi+1e-8*eye(nPi))';
        catch
            %             fprintf('err')
            obj=inf;
            return
        end
    end
    P_chol(1:ind(di)+ind(di+1)+1,1:ind(di)+ind(di+1)+1) = U;

end

if ini_flag == 0
    obj = inf;
    return;
end

R1 = real(triu(qr([Rt(:,1:Nth)*P_chol Rt(:,Nth+1); sqrt(sigma)*eye(Nth) zeros(Nth,1)])));
R = R1(1:Nth+1,:);
R1 = R(1:Nth,1:Nth);
R2 = R(1:Nth,Nth+1);
r = R(end,Nth+1);
clear R;

if  cond_flag ~= 1 || chol_flag ~=1
    obj = 1/eps;
else
    obj = r^2/sigma + 2*sum(log(abs(diag(R1))))+ (Ney-Nth)*log(sigma)+1*(c_sign-floor(c_sign))^2;
end

if nargout >1
    condNb = cond((R1'*R1));
    xest = P_chol/R1*R2;
    R1inv = eye(Nth)/R1; % R1^{-1}
    dof = Nth - sigma*sum(R1inv(:).^2);
end



