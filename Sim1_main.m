clear all
% c = parcluster('local');
% c.NumWorkers = 80;
% parpool(80);

%% system generation
z=tf('z');
%transfer function
G=1.550*(z^2-2.035*z+1.052)*(z^2-1.844*z+0.9391)/(z^2*(z-0.9514)*(z-0.9511));
C=0.4102*(z+1)/(z-0.7265);

%  G=1/(1/(z-0.969)+3/(z-1.0258));
% generate data if needed

inputtype= {'white'};
% data_generation_unstable(1000,10,idpoly(G),inputtype,'gauss')
%% parameters initalization
le=150;
ri=150;
%% true ground
G_poly = idpoly(G);
[r,p,k]= residue(G_poly.F,G_poly.B);
p_abs = abs(p);
[b_s,a_s] = residue(r(find(p_abs<1)),p(find(p_abs<1)),0);
[b_u,a_u] = residue(-r(find(p_abs>1))./p(find(p_abs>1))./p(find(p_abs>1)), 1./p(find(p_abs>1)),0);
Ts = 1;
H_l = tf(real(b_u),a_u,Ts);
H_r = tf(real(b_s),a_s,Ts);
[theta_r,T_r]=impulse(H_r,1:ri);
[theta_l,T_l]=impulse(H_l,1:le);
leftside=[-real(sum(r(find(p_abs>1))./p(find(p_abs>1)))); theta_l];
leftside(1:numel(k))=leftside(1:numel(k))+k';

theta_true = [flip(leftside,1); theta_r];

plot(theta_true);


Num=10;
snr = 10*ones(1,Num);

    % data_path = [path '/Data/uniformnoise.mat']; data_path = [path
    % '/Data/databank_N1000_repi10'];
    SYS= repmat({idpoly(G)}, Num,1);


    %D1: color noise
     return_file_name = data_generation_unstable_randsnr(2000,Num,SYS,inputtype,'gauss',snr);
    %D2: white noise
%     return_file_name ='databank_color_N2000_repi1000.mat';
     %data_generation_unstable_randsnr2(N,Num,theta_true,inputtype,'gauss', le,ri, snr);
    fprintf('.......generating data completed.........')
    data_path = [return_file_name];

for N=[2000 600]
    samplesize = N;

    %% system identification
    kernel_num=6;
    FIT = zeros(kernel_num+1,Num);
    DOF = zeros(kernel_num,Num);
    OBJ = zeros(kernel_num,Num);
    HP = cell(1,Num);
    HPI = cell(1,Num);
    EstSys_EB= cell(1,Num);
    for ite= 1:Num

        whichinput = ite;
        whichexp = [ite,ite];
        kernel = 'LS';


            if N> (le+ri+1)*2  % Least square estimate, only works when N>le+ri+1
                [fit_ls, ~,~, EstSys_EB_ls,~,~] = krls(data_path,whichinput,samplesize,whichexp,'nonwin',le,ri,'DCB-DC',{'LS'},theta_true   );
            else
                fit_ls=nan;
                EstSys_EB_ls=nan*ones(1,ri+le+1);
            end

            Methods = {'EB_GS'};
            kernel = 'NC-TC';
            fprintf(['current kernel is:' kernel]);
            [fit_r, dof_r,obj_r, EstSys_EB_r,hp_r, hpi_r] = krls(data_path,whichinput,samplesize,whichexp,'nonwin',le,ri,kernel,Methods,theta_true,zeros(4,1) );
            kernel = 'NCDB-TC';
            fprintf(['current kernel is:' kernel]);
            [fit_a1, dof_a1,obj_a1, EstSys_EB_a1,hp_a1,hpi_a1] = krls(data_path,whichinput,samplesize,whichexp,'nonwin',le,ri,kernel,Methods,theta_true ,zeros(4,1));
            kernel = 'NCSI-TC';
            fprintf(['current kernel is:' kernel]);
            [fit_b1, dof_b1,obj_b1, EstSys_EB_b1,hp_b1,hpi_b1] = krls(data_path,whichinput,samplesize,whichexp,'nonwin',le,ri,kernel,Methods,theta_true ,zeros(6,1));
            kernel = 'NCDB-DC';
            fprintf(['current kernel is:' kernel]);
            [fit_c1, dof_c1,obj_c1, EstSys_EB_c1,hp_c1,hpi_c1] = krls(data_path,whichinput,samplesize,whichexp,'nonwin',le,ri,kernel,Methods,theta_true , hp_a1');
            kernel = 'NCSI-DC';
            fprintf(['current kernel is:' kernel]);
            [fit_d1, dof_d1,obj_d1, EstSys_EB_d1,hp_d1,hpi_d1] = krls(data_path,whichinput,samplesize,whichexp,'nonwin',le,ri,kernel,Methods,theta_true, hp_b1');
            kernel = 'NCSI-FO';
            fprintf(['current kernel is:' kernel]);
            [fit_e1, dof_e1,obj_e1, EstSys_EB_e1,hp_e1,hpi_e1] = krls(data_path,whichinput,samplesize,whichexp,'nonwin',le,ri,kernel,Methods,theta_true, hp_d1' );

            FIT(:,ite) = [fit_r;fit_a1;fit_b1;fit_c1;fit_d1;fit_e1;fit_ls];
            DOF(:,ite) = [dof_r;dof_a1;dof_b1;dof_c1;dof_d1;dof_e1];
            OBJ(:,ite) = [obj_r;obj_a1;obj_b1;obj_c1;obj_d1;obj_e1];
            HP{ite} = { hp_r,hp_a1 hp_b1 ,hp_c1, hp_d1,hp_e1};
            HPI{ite} = { hpi_r,hpi_a1 hpi_b1 ,hpi_c1, hpi_d1,hpi_e1};
            EstSys_EB{ite}= [EstSys_EB_r;EstSys_EB_a1;EstSys_EB_b1;EstSys_EB_c1;EstSys_EB_d1;EstSys_EB_e1;EstSys_EB_ls];
        % catch
        %     fprintf(['error in the system /n current kernel is:', kernel, 'ite=',num2str(ite)]);
        % end

    end

    % load(data_path);
    SNR=snr;
    DATA=Datayu;

    text=['Blanken2020_' inputtype{1} '_input_' num2str(N) '_snr_rand_four kernel_with_EBGCV.mat']
    % plot(-le:ri, theta_true,'*', -le:ri, LS_est,'--', -le:ri,
    % EstSys_EB_a,'r',-le:ri, EstSys_EB_b,'b')
    save(text,'FIT','DOF','SYS','OBJ','HP','HPI','SNR','DATA','EstSys_EB');
end

