function K_tc=tc_kernel_DIB_DC(x,le,ri,rho)
lams=x(1);
lamu=x(2);
sqcs=x(3);
sqc0=x(4);
sqcu=x(5);
rhos=x(6);
rhou=x(7);
m=le+ri+1;
K_tc=zeros(m,m);
for i =1:ri
    for j= 1:ri
        K_tc(le+1+i,le+1+j) = sqcs^2*lams^((i+j)/2)*rhos^(abs(i-j));
    end
end
for i =1:le
    for j= 1:le
        K_tc(le+1-i,le+1-j) =sqcu^2*lamu^((i+j)/2)*rhou^(abs(i-j));
    end
end
    for i = 1:ri
        K_tc(le+1+i,le+1) =sqc0*sqcs *(lams)^(i/2)*rhos^i;
        K_tc(le+1,le+1+i) =sqc0*sqcs *(lams)^(i/2)*rhos^i;
    end
%  if rho==1
%     for i =1:ri
%     for j= 1:le
%         K_tc(le+1+i,le+1-j) =sqcs*sqcu *(lams)^(i/2)*(lamu)^(j/2)*rhos^i*rhou^j;
%         K_tc(le+1-j,le+1+i) =sqcs*sqcu *(lams)^(i/2)*(lamu)^(j/2)*rhos^i*rhou^j;
%     end
%     end
%     for i = 1:ri
%         K_tc(le+1+i,le+1) =sqc0*sqcs *(lams)^(i/2)*rhos^i;
%         K_tc(le+1,le+1+i) =sqc0*sqcs *(lams)^(i/2)*rhos^i;
%     end
%     for i = 1:le
%         K_tc(le+1-i,le+1) =sqc0*sqcu *(lamu)^(i/2)*rhou^i;
%         K_tc(le+1,le+1-i) =sqc0*sqcu *(lamu)^(i/2)*rhou^i;
%     end
%     
%  end
 K_tc(le+1,le+1)=sqc0^2;
end