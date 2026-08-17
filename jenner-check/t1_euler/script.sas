proc iml;
/* #############################: EUELERS METHOD */
/* create module for equation */
start f(y,t);
return y - t##2 +1;
finish;


/* create Euler's method module  */
start Euler(t0,t1,n);
/* declare given values */
a = 0;
b = 2;
y0 = 0.5;
/* stepsize equation */
h = (b - a)/n;
wo = y0;
/* create table to show Euler's algorithm solutions */
T = j(n+1,5);

do i=1 to n+1;
T[i,1]=i-1;
end;
/* fill in  rows using Euler's Method */
T[1,2]=t0;
T[1,3]=wo;
T[1,4]=h#f(wo,t0);
T[1,5]=wo+h#f(wo,t0);

do j = 2 to n+1;
T[j,2] = t1;
T[j,3] = T[j-1,5];
T[j,4] = h#f(T[j-1,5],T[j,2]);
T[j,5] = T[j-1,5] + h#f(T[j-1,5],T[j,2]);
t1 = t1+h;
end;

l = {"i" "ti" "wi" "hf(ti,wi)" "wi+1"};
name = {"Eulers Method"};
print T[colname =l label = name];
return T;
finish;

E = Euler(0,0.5,4);
print E;
