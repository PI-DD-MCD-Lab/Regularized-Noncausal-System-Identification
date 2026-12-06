function K_tc=tc_kernel_blanken(x,le,ri)
lams=x(1);
lamu=x(2);
sqcs=x(3);
sqc0=x(4);
sqcu=x(5);
m=le+ri+1;
K_tc= zeros(m);
K_tc(le+1,le+1)=sqc0^2;
for i =1:ri
    for j= 1:ri
        K_tc(le+1+i,le+1+j) =sqcs^2*min(lams^i,lams^j);
    end
end
for i =1:le
    for j= 1:le
        K_tc(le+1-i,le+1-j) =sqcu^2*min(lamu^i,lamu^j);
    end
end

for i= 1:ri
        K_tc(le+1+i,le+1) =sqc0*sqcs*lams^i;
%         K_tc(r+1-i,r+1) =lam2^i;
%         K_tc(r+1,r+1-i) =lam2^i;
        K_tc(le+1,le+1+i) =sqc0*sqcs*lams^i;
end      
for i= 1:le
        K_tc(le+1-i,le+1) =sqc0*sqcu*lamu^i;
%         K_tc(r+1-i,r+1) =lam2^i;
%         K_tc(r+1,r+1-i) =lam2^i;
        K_tc(le+1,le+1-i) =sqc0*sqcu*lamu^i;
end      
for i =1:ri
    for j= 1:le
        K_tc(le+1+i,le+1-j) =sqcs*sqcu*min(lams^i,lamu^j);
        K_tc(le+1-j,le+1+i) =sqcs*sqcu*min(lams^i,lamu^j);
    end
end
end