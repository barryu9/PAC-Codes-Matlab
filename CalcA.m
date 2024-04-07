function [P0,P1] = CalcA(n,u)

i=length(u);
if n==1
    P0 = [0,1];
    P1 = [1,0];
else
    if mod(i,2) == 0
        u_even=u(1:2:i);
        u_odd=u(2:2:i);
        [f0,f1]=CalcA(n/2,mod(u_even+u_odd,2));
        [g0,g1]=CalcA(n/2,u_odd);
        P0=conv(f0,g0)+conv(f1,g1);
        P1=conv(f0,g1)+conv(f1,g0);
    else
        u_even=u(1:2:i-1);
        u_odd=u(2:2:i-1);
        [f0,f1]=CalcA(n/2,mod(u_even+u_odd,2));
        [g0,g1]=CalcA(n/2,u_odd);
        if u(i)==0
            P0=conv(f0,g0);
            P1=conv(f1,g1);
        else
            P0=conv(f1,g0);
            P1=conv(f0,g1);
        end
    end
end
end

