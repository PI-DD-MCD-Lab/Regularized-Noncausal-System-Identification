function return_filename = data_generation_unstable_randsnr2(N,repi,SYS,inputtype,noisetype,le,ri, snr)
M = 1000 + N;
Data_csv = [];
System_csv = [];
system=SYS;
for k = 1 : repi
    disp(['Loop: ',int2str(k)])
    
    % input types
    
    switch inputtype{1}
        
        case 'white'
            
%             if nargin == 5   
%             fb_low = fd_range(1);
%             fd_upper = fd_range(2);
%             u = idinput(M,'rgs',[0,0.95]);
            u =  idinput(M,'rgs');
            
%             end
            
        case 'filtered'
            
           u_ori =  idinput(M,'rgs');
           u = lowpass(u_ori, 0.9-0.2*floor((k-1)/100));

    end

    ytrue = zeros(size(u));
    for iii= le+1:M-ri
        ytrue(iii)= flip(SYS)'* u(iii-le:iii+ri);
    end
    switch noisetype
        case 'gauss'
            noise = randn(N,1);
        case 'uniform'
            noise = rand(N,1)-0.5;
    end
    noise = (noise - mean(noise))*std(ytrue)/std(noise)/sqrt(snr(k));
    y = ytrue(end-N+1-ri:end-ri) + noise;
    u = u(end-N+1-ri:end-ri);


    Datayu{k,1} = iddata(y,u);
    System{k,:} = system;
    Noise(k,:) = noise;
    Snr(k,:) = snr(k);
    

end



if isequal(inputtype,'filtered')

    System_filter{k,:} = Syst_filter;
    return_filename = ['databank' '_' 'N' int2str(N) '_' 'repi' int2str(repi) '_' 'poleub' num2str(poleub) '_' 'inputtype' '_' inputtype '.mat'];
    save(return_filename,'System','Datayu','Snr','Noise','System_filter')

else

    return_filename = ['databank_white_' '_' 'N' int2str(N) '_' 'repi' int2str(repi) '.mat'];
    save(return_filename,'System','Datayu','Snr','Noise');


end

