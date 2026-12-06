function  [Fit, Dof, Obj,out_EstSys,Hp,Hpi] = krls(dataname,whichinput,samplesize,range,NonZ,le,ri,kernel,Methods, theta_t,hp_i)
load(dataname);
try
Data = Datayu;
catch
    Data=DATA;
end
% Datayu = [];
if isa(Data{1}, 'cell')
    Data = Data{whichinput};
end
% np = 200; % the number of the parameters
% kernel = 'TC';
lb = range(1);
ub = range(2);

Hp = [];
Hpi=[];
Sigma = [];
Fit = [];
Dof = [];
Obj = [];
Noi=[];
% Methods = {'MSEg', 'Sg', 'MSEy', 'Sy', 'GCV', 'EEB', 'EB', 'BIC'};
% Methods = {'Sy', 'GCV','LOOCV'};
Methods_string = [];
for k = 1 : length(Methods)
    if ~iscell(Methods{k})
        eval(['EstSys_' Methods{k} '=' '[' ']' ';']);
        Methods_string = [Methods_string '_' Methods{k}];
    else
        for l = 1 : length(Methods{k})
            eval(['EstSys_' int2str(Methods{k}{l}) 'FOLD' '=' '[' ']' ';']);
            Methods_string = [Methods_string '_' int2str(Methods{k}{l}) 'FOLD'];
        end
    end
end
% filename = ['rt\IT_' int2str(whichinput)  '\sz_' int2str(samplesize) '\NoSys_' int2str(MC) Methods_string];

for j = lb : ub
    disp([int2str(whichinput) ' ' int2str(samplesize) ' ' 'Loop: ',int2str(j)])
%     system = System{j};
%     theta_true = calculating_impulse_by_difference_equation(system.f(2:end),system.b(2:end),1,1,ri);
    
    switch NonZ
        
        case 'nonwin'
            
            data = Data{j}(1:samplesize);
            
        case 'zero'
            
            data = Data{j}(1:samplesize);
            data = [iddata(zeros(ri,1),zeros(ri,1)); data]; % the unknown inputs
            %     are set to zero.
            
    end
    
    %     % Estimate models
    tic
    for k = 1 : length(Methods)
        
        try
        switch Methods{k}
            
            case 'MSEG'

                [M_MSEG estin_MSEG] = rfir_mseg(data,[ri, 1],kernel,theta_t');
                Sigma = [Sigma; M_MSEG.NoiseVariance];
                theta_MSEG = M_MSEG.b(2:end);
                EstSys_MSEG = [EstSys_MSEG; theta_MSEG];
                Hp = [Hp, estin_MSEG.Hyperparameter];
                Dof = [Dof, estin_MSEG.dof];
                Fit = [Fit, gof(theta_t,theta_MSEG)];

            case 'LS'

                [M_LS estin_LS] = rfir_ls(data,[le, ri],'DCB-DC');
               
                theta_LS = M_LS.b(1:end);
                EstSys_LS = [EstSys_LS; theta_LS];
                Fit = [Fit, gof(theta_t,theta_LS)];  
                out_EstSys=theta_LS;
                
            case 'SG'

                [M_SG estin_SG] = rfir_sureg(data,[ri, 1],kernel);
                theta_SG = M_SG.b(2:end);
                EstSys_SG =  [EstSys_SG; theta_SG];
                Hp = [Hp, estin_SG.Hyperparameter];
                Dof = [Dof, estin_SG.dof];
                Fit = [Fit, gof(theta_t,theta_SG)];

            case 'MSEY'

                [M_MSEY estin_MSEY] = rfir_msey(data,[ri, 1],kernel,theta_t');
                theta_MSEY = M_MSEY.b(2:end);
                EstSys_MSEY = [EstSys_MSEY; theta_MSEY];
                Fit = [Fit, gof(theta_t,theta_MSEY)];
                Hp = [Hp, estin_MSEY.Hyperparameter];
                Dof = [Dof, estin_MSEY.dof];

            case 'SY'

                [M_SY estin_SY] = rfir_surey(data,[ri, 1],kernel);
                theta_SY = M_SY.b(2:end);
                EstSys_SY =  [EstSys_SY; theta_SY];
                Fit = [Fit, gof(theta_t,theta_SY)];
                Hp = [Hp, estin_SY.Hyperparameter];
                Dof = [Dof, estin_SY.dof];
                
            case 'NEWSY'

                [M_NEWSY estin_NEWSY] = rfir_newsurey(data,[ri, 1],kernel);
                theta_NEWSY = M_NEWSY.b(2:end);
                EstSys_NEWSY =  [EstSys_NEWSY; theta_NEWSY];
                Fit = [Fit, gof(theta_t,theta_NEWSY)];
                Hp = [Hp, estin_NEWSY.Hyperparameter];
                Dof = [Dof, estin_NEWSY.dof];               

            case 'LOOCV'

                [Ms_LOOCV estin_LOOCV] = rfir_loocv(data,[ri, 1],kernel);
                theta_LOOCV = Ms_LOOCV.b(2:end);
                EstSys_LOOCV = [EstSys_LOOCV; theta_LOOCV];
                Fit = [Fit, gof(theta_t,theta_LOOCV)];
                Hp = [Hp, estin_LOOCV.Hyperparameter];
                Dof = [Dof, estin_LOOCV.dof];

            case 'GCV'

                [Ms_GCV estin_GCV] = rfir_gcv(data,[le, ri],kernel);
                theta_GCV = Ms_GCV.b(1:end);
                EstSys_GCV = [EstSys_GCV; theta_GCV];
                Fit = [Fit, gof(theta_t,theta_GCV)];
                Hp = [Hp, estin_GCV.Hyperparameter];
                Dof = [Dof, estin_GCV.dof];
                Obj = [Obj, estin_GCV.obj];
                Noi = [Noi, Ms_GCV.NoiseVariance];
                Hpi = [Hpi, estin_GCV.IniHyperparameter]
                out_EstSys=theta_GCV;
            case 'EEB'

                [M_EEB estin_EEB] = rfir_eeb(data,[ri, 1],kernel,theta_t');
                theta_EEB = M_EEB.b(2:end);
                EstSys_EEB = [EstSys_EEB; theta_EEB];
                Fit = [Fit, gof(theta_t,theta_EEB)];
                Hp = [Hp, estin_EEB.Hyperparameter];
                Dof = [Dof, estin_EEB.dof];
            case 'EB_LOOP'
                [M_EB_LOOP, estin_EB_LOOP] = rfir_eb_ncausal_batchopt(data,[le, ri],kernel);
                theta_EB_LOOP = M_EB_LOOP.b(1:end);
                EstSys_EB_LOOP = [EstSys_EB_LOOP; theta_EB_LOOP];
                Fit = [Fit, gof(theta_t,theta_EB_LOOP)];
                Hp = [Hp, estin_EB_LOOP.Hyperparameter];
                Dof = [Dof, estin_EB_LOOP.dof];
                Obj = [Obj, estin_EB_LOOP.obj];
                Noi = [Noi, M_EB_LOOP.NoiseVariance];
                Hpi = [Hpi, estin_EB_LOOP.IniHyperparameter];
                out_EstSys=theta_EB_LOOP;
            case 'EB_GA'
                [M_EB_GA, estin_EB_GA] = rfir_eb_ncausal_ga(data,[le, ri],kernel);
                theta_EB_GA = M_EB_GA.b(1:end);
                EstSys_EB_GA = [EstSys_EB_GA; theta_EB_GA];
                Fit = [Fit, gof(theta_t,theta_EB_GA)];
                Hp = [Hp, estin_EB_GA.Hyperparameter];
                Dof = [Dof, estin_EB_GA.dof];
                Obj = [Obj, estin_EB_GA.obj];
                Noi = [Noi, M_EB_GA.NoiseVariance];
                Hpi = [Hpi, estin_EB_GA.IniHyperparameter];
                out_EstSys=theta_EB_GA;
            case 'EB_GS'
                [M_EB_GS, estin_EB_GS] = rfir_eb_ncausal_gs(data,[le, ri],kernel,{'hp',hp_i});
                theta_EB_GS = M_EB_GS.b(1:end);
                EstSys_EB_GS = [EstSys_EB_GS; theta_EB_GS];
                Fit = [Fit, gof(theta_t,theta_EB_GS)];
                Hp = [Hp, [estin_EB_GS.Hyperparameter]];
                Dof = [Dof, estin_EB_GS.dof];
                Obj = [Obj, estin_EB_GS.obj];
                Noi = [Noi, M_EB_GS.NoiseVariance];
                Hpi = [Hpi, estin_EB_GS.IniHyperparameter];
                out_EstSys=theta_EB_GS;
            case 'EB'
                [M_EB, estin_EB] = rfir_eb_ncausal(data,[le, ri],kernel);
                theta_EB = M_EB.b(1:end);
                EstSys_EB = [EstSys_EB; theta_EB];
                Fit = [Fit, gof(theta_t,theta_EB)];
                Hp = [Hp, estin_EB.Hyperparameter];
                Dof = [Dof, estin_EB.dof];
                Obj = [Obj, estin_EB.obj];
                Noi = [Noi, M_EB.NoiseVariance];
                Hpi = [Hpi, estin_EB.IniHyperparameter];
                out_EstSys=theta_EB;
            case 'GMLE'

                [M_GMLE estin_GMLE] = rfir_gmle(data,[ri, 1],kernel);
                theta_GMLE = M_GMLE.b(2:end);
                EstSys_GMLE = [EstSys_GMLE; theta_GMLE];
                Fit = [Fit, gof(theta_t,theta_GMLE)];
                Hp = [Hp, estin_GMLE.Hyperparameter];
                Dof = [Dof, estin_GMLE.dof];      

            case 'GMLENS'

                [M_GMLENS estin_GMLENS] = rfir_gmle_nosigma(data,[ri, 1],kernel);
                theta_GMLENS = M_GMLENS.b(2:end);
                EstSys_GMLENS = [EstSys_GMLENS; theta_GMLENS];
                Fit = [Fit, gof(theta_t,theta_GMLENS)];
                Hp = [Hp, estin_GMLENS.Hyperparameter];
                Dof = [Dof, estin_GMLENS.dof];                 

            case 'BIC'

                [M_BIC estin_BIC] = rfir_bic(data,[ri, 1],kernel);
                theta_BIC = M_BIC.b(2:end);
                EstSys_BIC = [EstSys_BIC; theta_BIC];
                Fit = [Fit, gof(theta_t,theta_BIC)];
                Hp = [Hp, estin_BIC.Hyperparameter];
                Dof = [Dof, estin_BIC.dof];

           case 'OG'

                [M_OG estin_OG] = rfir_og(data,[ri, 1],kernel,theta_t');
                theta_OG = M_OG.b(2:end);
                EstSys_OG = [EstSys_OG; theta_OG];
                Fit = [Fit, gof(theta_t,theta_OG)];
                Hp = [Hp, estin_OG.Hyperparameter];
                Dof = [Dof, estin_OG.dof];

           case 'OGP12'

                [M_OGP12 estin_OGP12] = rfir_og_part12(data,[ri, 1],kernel,theta_t');
                theta_OGP12 = M_OGP12.b(2:end);
                EstSys_OGP12 = [EstSys_OGP12; theta_OGP12];
                Fit = [Fit, gof(theta_t,theta_OGP12)];
                Hp = [Hp, estin_OGP12.Hyperparameter];
                Dof = [Dof, estin_OGP12.dof];              

           case 'OGP1'

                [M_OGP1 estin_OGP1] = rfir_og_part1(data,[ri, 1],kernel,theta_t');
                theta_OGP1 = M_OGP1.b(2:end);
                EstSys_OGP1 = [EstSys_OGP1; theta_OGP1];
                Fit = [Fit, gof(theta_t,theta_OGP1)];
                Hp = [Hp, estin_OGP1.Hyperparameter];
                Dof = [Dof, estin_OGP1.dof];              

           case 'OGP2'
               
               try
                    [M_OGP2 estin_OGP2] = rfir_og_part2(data,[ri, 1],kernel,theta_t');
                    theta_OGP2 = M_OGP2.b(2:end);
                    EstSys_OGP2 = [EstSys_OGP2; theta_OGP2];
                    Fit = [Fit, gof(theta_t,theta_OGP2)];
                    Hp = [Hp, estin_OGP2.Hyperparameter];
                    Dof = [Dof, estin_OGP2.dof];       
               catch
                    theta_OGP2 = zeros(1,ri);
                    EstSys_OGP2 = [EstSys_OGP2; theta_OGP2];
                    Fit = [Fit, 0];
                    Hp = [Hp, [0,0]];
                    Dof = [Dof, 0];  
               end
                   

           case 'OY'

                [M_OY estin_OY] = rfir_oy(data,[ri, 1],kernel,theta_t');
                theta_OY = M_OY.b(2:end);
                EstSys_OY = [EstSys_OY; theta_OY];
                Fit = [Fit, gof(theta_t,theta_OY)];
                Hp = [Hp, estin_OY.Hyperparameter];
                Dof = [Dof, estin_OY.dof];

           case 'OYP12'

                [M_OYP12 estin_OYP12] = rfir_oy_part12(data,[ri, 1],kernel,theta_t');
                theta_OYP12 = M_OYP12.b(2:end);
                EstSys_OYP12 = [EstSys_OYP12; theta_OYP12];
                Fit = [Fit, gof(theta_t,theta_OYP12)];
                Hp = [Hp, estin_OYP12.Hyperparameter];
                Dof = [Dof, estin_OYP12.dof];              

           case 'OYP1'

                [M_OYP1 estin_OYP1] = rfir_oy_part1(data,[ri, 1],kernel,theta_t');
                theta_OYP1 = M_OYP1.b(2:end);
                EstSys_OYP1 = [EstSys_OYP1; theta_OYP1];
                Fit = [Fit, gof(theta_t,theta_OYP1)];
                Hp = [Hp, estin_OYP1.Hyperparameter];
                Dof = [Dof, estin_OYP1.dof];              

           case 'OYP2'
               
               try
                    [M_OYP2 estin_OYP2] = rfir_oy_part2(data,[ri, 1],kernel,theta_t');
                    theta_OYP2 = M_OYP2.b(2:end);
                    EstSys_OYP2 = [EstSys_OYP2; theta_OYP2];
                    Fit = [Fit, gof(theta_t,theta_OYP2)];
                    Hp = [Hp, estin_OYP2.Hyperparameter];
                    Dof = [Dof, estin_OYP2.dof]; 
                    
               catch
                    theta_OYP2 = zeros(1,ri);
                    EstSys_OYP2 = [EstSys_OYP2; theta_OYP2];
                    Fit = [Fit, 0];
                    Hp = [Hp, [0,0]];
                    Dof = [Dof, 0]; 
               end

           case 'NEW'

                [M_NEW estin_NEW] = rfir_new(data,[ri, 1],kernel);
                theta_NEW = M_NEW.b(2:end);
                EstSys_NEW = [EstSys_NEW; theta_NEW];
                Fit = [Fit, gof(theta_t,theta_NEW)];
                Hp = [Hp, estin_NEW.Hyperparameter];
                Dof = [Dof, estin_NEW.dof];  
            
            otherwise
                
                disp(['The method ''' Methods{k} ''' does not exist'])
        end

        catch e
             rethrow(e);
                
        end
        
    end
    toc
    Info = ['The result is produced for the input ' int2str(whichinput) ', kernel ' kernel ', samplesize ' int2str(samplesize) ',NonZ ' NonZ ',NoSys ' int2str(lb) '-' int2str(j) ',by the different methods ' Methods_string];
    filename = ['rt_IT_' int2str(whichinput)  '_sz_' int2str(samplesize) '_NonZ_' NonZ '_NoSys_' int2str(lb) '--' int2str(j) Methods_string];
    Fit_Reshape = reshape(Fit,[],j - lb + 1)';
    Hp_Reshape = reshape(Hp,[],j - lb + 1)';
    Dof_Reshape = reshape(Dof,[],j - lb + 1)';
    save(filename,'Info','EstSys*','Sigma','Hp_Reshape','Fit_Reshape','Dof_Reshape')
    
    if j > lb
        
        filename_del = ['rt_IT_' int2str(whichinput)  '_sz_' int2str(samplesize) '_NonZ_' NonZ '_NoSys_' int2str(lb) '--' int2str(j-1) Methods_string];
        delete([filename_del '.mat'])
        
    end
    
end

Fit = reshape(Fit,[],j - lb + 1)';
Hp = reshape(Hp,[],j - lb + 1)';
Dof = reshape(Dof,[],j - lb + 1)';
filename_final = ['rt_IT_' int2str(whichinput)  '_kernel_' kernel '_NonZ_' NonZ '_NoSys_' int2str(lb) '-' int2str(ub) Methods_string];
% save(filename_final,'Info','EstSys*','Sigma','Hp','Fit','Dof')
delete([filename '.mat'])

    

    
   