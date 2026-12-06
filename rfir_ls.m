function  [M, estinfo] = rfir_gcv(varargin)
%new_rfir	Construct an FIR model using regularization method.
%
%   M = new_rfir(z,nb,kernel) or
%   M = new_rfir(z,[nb,nk],kernel) or
%   M = new_rfir(z,{nb,nk},kernel)
%
%   estimate an FIR model represented by:
%   y(t) = B(q) u(t-nk) +  e(t)
%   where:
%       nb = order of B polynomial + 1
%       nk = input delay (in number of samples)
%       Ny = number of output
%       Nu = number of inputs
%
%   The estimated model is delivered as an IDPOLY object. Type "help
%   idpoly" for more information on IDPOLY objects.
%
%   Output:
%       M : IDPOLY model containing estimated values for B
%       polynomials along with their structure information. When Ny = 1,
%       M is a multi-input idpoly model. When Ny > 1, Jl is temporarily
%       a Ny by 1 cell array with each element as a multi-input idpoly model.
%       In the future version, Jl will be a multi-input-multi-ouput idpoly model.
%
%   Inputs:
%       z : The estimation data as an IDDATA. Use IDDATA object for input-output
%       time domain signals. Type "help iddata" for more information.
%
%       nb and nk: Orders and delays of the FIR model. nb must be specified
%       but nk can be omitted and the default value of nk is 1. Both nb and
%       nk can be scalar, which assumes all FIR models will have the same
%       order and input delay. nb can also be a Ny by 1 column vector, each
%       element of which indicates the order of all FIR models associated
%       with that ouput. nk can also be a Ny by Nu matrix, through which the
%       delays of each FIR model can be set individually.
%
%       kernel: the structure of the regularization matrix. The following
%       kernels are supported:
%            CS: qubic spline kernel
%            SE: squared exponential kernel
%            SS: stable spline kernel
%            HF: high frequency stable spline kernel
%            DI: diagonal kernel
%            TC: tuned and correlated kernel
%            DC: diagonal and correlated kernel
%       kernel can be a char (e.g., kernel = 'DC'), which assumes all FIR models
%       use the same kernel. kernel can also be a Ny by Nu cell array,
%       through which the kernels of each FIR model can be set individually.
%       More information about the structure of the regularization matrix and
%       the regulariation method can be found in literature.
%
%
%  Author: Tianshi Chen
% check No. of inputs
narginchk(3,3); % data, [nb nk], kernel

% front matter
% decomopse the inputs and check applicability
for j = 1:length(varargin)
    if isa(varargin{j},'iddata')
        data = varargin{j};
    else if isscalar(varargin{j}) || isnumeric(varargin{j})
            nbnk = varargin{j};
        else if ischar(varargin{j})
                kernel = upper(varargin{j});
            else if iscell(varargin{j})
                    tmp = varargin{j};
                    if isnumeric(tmp{1})
                        nbnk = tmp;
                    else
                        kernel = upper(tmp);
                    end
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
    	if ~strcmp(kernel{j,i},{'DCB-DC' 'CS' 'SE' 'DI' 'SS' 'HF' 'TC' 'DC' 'NEW1' 'NEW11' 'DCB-TC' 'DIB-TC' 'DIB-BLANKEN','OB','OB2'})
            error(['Error in output channel No.' num2str(j) ': No such kernel ' kernel{j,i} ' supported.']);
        end
    end
end



% main body

th = cell(Ny,1);
obj = zeros(Ny,1);
sigma = zeros(Ny,1);
for j = 1:Ny
    z = data(:,j,:);
    [th{j}, ~, sigma(j)] = qrfactor_Phi(z,le(j,:),ri(j,:));
    %      ff = @(x)nglglklhd_simp(x,Rt, Ney, kernel(j,:),sigma(j),indth(j,:), indhp(j,:));
    %      [hp{j} obj(j) exflg(j) otpt{j}] = fminsearch(ff,hpini{j});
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
        md = idpoly(1,[thtmp(1:indth(j,i)+1+indth(j,i+1))']);
        mtmp = [mtmp md];
    end
    
    mtmp.NoiseVariance =  sigma(j);
    estinfo = mtmp.estimationinfo;
    estinfo.Status =  ['estimated ' 'model'];
    estinfo.Method =  'new_rfir';
    estinfo.DataLength =  Nd;
    estinfo.DataDomain =  'Time';
    estinfo.InitialState ='Zero';
    %     estinfo.Optimizationinfo = struct('Minimizer','fmincon', 'options', options, 'Gradient',gradient{j},'Hessian', hessian{j},'Exitflag', exflg(j),'Optinfo', otpt{j});
    estinfo.obj = obj(j);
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

function [X, Ney, sigma] = qrfactor_Phi(z,le,ri)

[Nd, ~, Nu, Ne] = size(z);
ind = cumsum(le+1+ri); ind = [0 ind]; % index of the estimated FIR parameters for each of Nu blocks
Nth = ind(end);
Rt = zeros(0,Nth+1);


dom = pvget(z,'Domain');

if lower(dom(1)) == 't'
    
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
    
end



% Calculate the variance of the measurement noise
    X = (Rt(:,1:Nth)'*Rt(:,1:Nth))\Rt(:,1:Nth)'*Rt(:,end);
    sigma = sum((Rt(:,end)-Rt(:,1:Nth)*X).^2)/(Ney-Nth);
    



