proc iml;
/* ###############: SIMPSONS RULE */

start f(x);
return sin(x##2)+sin(x##2)+((2/(3#constant('pi')))##0.5)#x;
finish;

start f4(x);
return 16#x##4#sin(x##2)-48#x##2#cos(x##2)-12#sin(x##2);
finish;

x = do(0,(((3#constant('pi'))/2)##0.5),0.05);
y = f4(x);
/* no. of iterations #Uses error module above*/
a=0;
b=((3#constant('pi'))/2)##0.5;
e4 = abs(f4(b)#(b-a)##5/2880);
print e4;

start ni(e4,e);
return sqrt(e4/e);
finish;

n = ni(e4,0.00001);
print n;

/* SIMPSONS RULE */

start simpson(a,b);
return (b-a)#(f(a)+4#f((a+b)/2)+f(b))/6;
finish;

s = simpson(0,(3#constant('pi')/2)##0.5);
print s;

start cSimpson(a,b,n);
p = {"i" "xi(h)" "f(xi)" "simpson"};
Tay = j(n+1,4);
h = (b-a)/n;

do i=1 to n+1;
Tay[i,1] = i-1;
Tay[i,2] = a+(i-1)#h;
Tay[i,3] = f(a+(i-1)#h);
end;

Tay[1,4] = Tay[1,3];
Tay[n+1,4] = Tay[n+1,3];

do i = 2 to n by 2;
Tay[i,4] = 4#Tay[i,3];
end;
do i=3 to n-1 by 2;
Tay[i,4] = 2#Tay[i,3];
end;


sumsim = sum(Tay[,4])#(h/3);
print sumsim;
print Tay[colname = p];
finish;

run cSimpson(0,(3#constant('pi')/2)##0.5,ceil(n));
