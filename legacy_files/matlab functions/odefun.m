function dydt = odefun(t,y)
r = 2;
K = 10;
dydt = r .* ( 1 - y(1) / K);
end