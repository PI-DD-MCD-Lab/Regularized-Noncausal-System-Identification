function return_filename = data_generation_unstable_randsnr(N,repi,SYS,inputtype,noisetype,snr)
M = 1000 + N;
Data_csv = [];
System_csv = [];
for k = 1 : repi
    disp(['Loop: ',int2str(k)])
    
    % input types
    
    switch inputtype{1}
        
        case 'white'
            
            u =  idinput(M,'rgs');

            
        case 'filtered'
            u =  idinput(M,'rgs',[0, 0.95]);
    end
    system = SYS{k};
    ytrue = sim(system,u);

    switch noisetype
        case 'gauss'
            noise = randn(N,1);
        case 'uniform'
            noise = rand(N,1)-0.5;
    end
    noise = (noise - mean(noise))/std(noise)*std(u)/(sqrt(snr(k)));
    y = u(end-N+1:end)+ noise;
    u = ytrue(end-N+1:end) ;

%         noise = (noise - mean(noise))/std(noise)*std(ytrue)/(snr);
%     SNR = std(ytrue)/std(noise);
%     y = u(end-N+1:end);
%     u = ytrue(end-N+1:end)+ noise ;


    Datayu{k,1} = iddata(y,u);
    System{k,:} = system;
    Noise(k,:) = noise;
    Snr(k,:) = snr(k);
    
%     theta_true = calculating_impulse_by_difference_equation(system.f(2:end),system.b(2:end),1,1,np)';
%     System_csv = [System_csv theta_true];
%     Data_csv =[Data_csv y u];
%                 for iii=1:N-350
%                 X(:, iii)=u(iii:iii+300);
%                 Y(iii)=y(iii+150);
%             end
%             plot(pinv(X')*Y')
% 
end



if isequal(inputtype,'filtered')


    return_filename = ['databank_filter_' 'N' int2str(N) '_' 'repi' int2str(repi) '.mat'];
    save(return_filename,'System','Datayu','Snr','Noise');

else

    return_filename = ['databank_white_' 'N' int2str(N) '_' 'repi' int2str(repi) '.mat'];
    save(return_filename,'System','Datayu','Snr','Noise');


end

