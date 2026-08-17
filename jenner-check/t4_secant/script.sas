proc iml;
/* #################: SECANT METHOD */
 
start g(x);
y = cos(x) - x;
return y;
finish;
pie = constant("pi");

start p(pn,pnminus);
pnplus = pn - (g(pn)*(pn - pnminus))/(g(pn) - g(pnminus));
return pnplus;
finish;

pa = 0.5;
pb = pie/4;
n = 7;

T = j(n,3);
colhead = {"i" "pn" "g(pn)"};
TableHead = {"SECANT METHOD"};
T[1,2] = pa;
T[1,3] = g(pa);
T[2,2] = pb;
T[2,3] = g(pb);
 
do i = 1 to n;
T[i,1] = i;
end;

do j = 3 to n;
pnplusone = p(pb,pa);
T[j,2] = pnplusone;
T[j,3] = g(pnplusone);
pa = pb;
pb = pnplusone;
end;

print T[colname = colhead LABEL = TableHead];
