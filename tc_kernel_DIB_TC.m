function K_tc=tc_kernel_DIB_TC(x,le,ri,rho)
lams=x(1);
lamu=x(2);
sqcs=x(3);
sqc0=x(4);
sqcu=x(5);
m=le+ri+1;
    t_s=abs(lams).^(1:ri); 
    triu_s = triu(repmat(t_s,ri,1),1);
    t_u=abs(lamu).^(1:le); 
    triu_u = triu(repmat(t_u,le,1),1);
    K_tc= blkdiag( sqcu^2* flip(flip((triu_u+triu_u'+diag(t_u)),1),2),sqc0^2, sqcs^2*(triu_s+triu_s'+diag(t_s)));
   
    for i = 1:ri
        K_tc(le+1+i,le+1) =sqc0*sqcs *lams^i;
        K_tc(le+1,le+1+i) =sqc0*sqcs *lams^i;
    end
    if rho==1
    for i =1:ri
    for j= 1:le
        K_tc(le+1+i,le+1-j) =sqcs*sqcu *lams^i*lamu^j;
        K_tc(le+1-j,le+1+i) =sqcs*sqcu *lams^i*lamu^j;
    end
    end
    for i = 1:ri
        K_tc(le+1+i,le+1) =sqc0*sqcs *lams^i;
        K_tc(le+1,le+1+i) =sqc0*sqcs *lams^i;
    end
    for i = 1:le
        K_tc(le+1-i,le+1) =sqc0*sqcu *lamu^i;
        K_tc(le+1,le+1-i) =sqc0*sqcu *lamu^i;
    end
    
   end

    %             for dk=1:nPi
%                 for dj=1:nPi
%                     Pi(dk,dj) =min(t(dk),t(dj));
%                 end
%             end


end