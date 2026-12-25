function test_bttools
% TEST_BTTOOLS  Self-contained checks of TEMatrix, MTL and MTLMatrix (about 10 s).
%
% Transfer errors are compared with their definition; the minimum tolerance level of the
% two one-sided z-tests (TOSZ) with its closed form
%     MTL = ( |m1 - m2| + z(0.95) * sqrt(s1^2 + s2^2) ) / m2 ,
% the smallest t for which the 90% confidence interval of m1 - m2 lies inside
% [-t*m2, t*m2] (m1 transferred, m2 observed, m2 > 0); the convolutions test (TOSC) with
% its defining property, recomputed on the same draws.

V1 = [34; 22.7; 36.4; 20];  S1 = [1.6; 1.55; 1.35; 0.77];    % 4 study sites: values, standard errors
V2 = [30 25 40];            S2 = [2 1.5 1.8];                % 3 policy sites
INC1 = [20; 25; 30; 35];    INC2 = [22 28 40];  el = 0.7;
F = (INC2./INC1).^el;                                        % income adjustment, 4-by-3
same = @(A,B,tol) isequal(size(A),size(B)) && max(abs(A(:) - B(:))) < tol;

%% TEMatrix: TE(i,j) = (V1(i)*F(i,j) - V2(j))/V2(j)
assert(same(TEMatrix(V1),(V1 - V1')./V1',1e-12),'TEMatrix(V1)');
assert(same(TEMatrix(V1,V2),(V1 - V2)./V2,1e-12),'TEMatrix(V1,V2)');
assert(same(TEMatrix(V1,V1),zeros(4,1),1e-12),'TEMatrix with two columns works element by element');
assert(same(TEMatrix(V1,INC1,el),(V1.*(INC1'./INC1).^el - V1')./V1',1e-12),'TEMatrix(V1,INC1,el)');
assert(same(TEMatrix(V1,V2,INC2./INC1,el),(V1.*F - V2)./V2,1e-12),'TEMatrix(V1,V2,INCmtx,el)');
assert(same(TEMatrix(V1,V2,INC1,INC2,el),(V1.*F - V2)./V2,1e-12),'TEMatrix(V1,V2,INC1,INC2,el)');
assert(same(TEMatrix(V1,V2,INC1',INC2',el),(V1.*F - V2)./V2,1e-12),'TEMatrix: income vectors in the other orientation');
assert(same(TEMatrix(V1.*ones(1,3),ones(4,1).*V2,INC1,INC2,el),(V1.*F - V2)./V2,1e-12),'TEMatrix with matrices');
assert(same(quiet(@() TEMatrix(V1',ones(4,1).*V2)),(V1 - V2)./V2,1e-12),'TEMatrix(row,matrix)');
W2 = [30; 25; 40; 21];  T2 = [2; 1.5; 1.8; 0.9];  J2 = [22; 28; 40; 31];   % 4 observed sites, compared element by element
Fe = (J2./INC1).^el;
assert(same(TEMatrix(V1,W2,INC1,J2,el),(V1.*Fe - W2)./W2,1e-12),'TEMatrix element by element with incomes');
assert(same(TEMatrix(V1,W2,INC1,J2',el),(V1.*Fe - W2)./W2,1e-12),'TEMatrix element by element: incomes of the observed sites as a row');
assert(same(TEMatrix(V1,W2,INC1',J2',el),(V1.*Fe - W2)./W2,1e-12),'TEMatrix element by element: both income vectors as rows');
assert(same(TEMatrix(V1,V2,25./INC1,el),(V1.*(25./INC1).^el - V2)./V2,1e-12),'TEMatrix(V1,V2,INCmtx,el) with one income ratio for each row');

%% MTL, two one-sided z-tests
z = norminv(0.95);
closed = @(m1,s1,m2,s2) (abs(m1 - m2) + z*sqrt(s1.^2 + s2.^2))./m2;
m = quiet(@() MTL([34 30],diag([1.6 2].^2)));
assert(abs(m - closed(34,1.6,30,2)) < 1e-6,'MTL against the closed form');
assert(abs(quiet(@() MTL([26 30],diag([1.6 2].^2))) - closed(26,1.6,30,2)) < 1e-6,'MTL, transferred value below the observed one');
assert(abs(quiet(@() MTL([34 30],diag([1.6 2].^2),2)) - m) < 1e-6,'MTL does not depend on the starting value');
for st = [0.2 2 10]                                          % many s.e. from the solution the constraints of fmincon are flat
    [ms,x] = quiet2(@() MTL([50 20],diag([2 1].^2),st));
    assert(abs(ms - closed(50,2,20,1)) < 1e-6 && abs(x*st - ms) < 1e-9,'MTL does not depend on the starting value: values far apart');
end
assert(abs(quiet(@() MTL([34;30],diag([1.6 2].^2))) - m) < 1e-6,'MTL with a column vector of means');
assert(abs(quiet(@() MTL([34 30],[1.6^2 1; 1 2^2])) - m) < 1e-6,'the covariance does not enter the z-tests');
[m2,x] = quiet2(@() MTL([34 30],diag([1.6 2].^2)));
assert(abs(m2 - m) < 1e-12 && abs(x*abs(34 - 30)/30 - m) < 1e-9,'MTL: mtl = mtl0*x');
assert(abs(quiet(@() MTL([34 30],diag([1.6 2].^2),[],0,[],[],optimoptions('fmincon','Display','off'))) - m) < 1e-5,'MTL with own fmincon options');

%% MTLMatrix
M = quiet(@() MTLMatrix(V1,S1,V2,S2));
assert(same(M,closed(V1,S1,V2,S2),1e-6),'MTLMatrix(v1,s1,v2,s2)');
assert(same(quiet(@() MTLMatrix(V1',S1',V2,S2)),M,1e-12),'MTLMatrix with v1 as a row');
Mi = quiet(@() MTLMatrix(V1,S1,V2,S2,INC1,INC2,el));
assert(same(Mi,closed(V1.*F,S1.*F,V2,S2),1e-6),'MTLMatrix with incomes');
assert(same(quiet(@() MTLMatrix(V1,S1,V2,S2,INC2./INC1,el)),Mi,1e-12),'MTLMatrix with a matrix of income ratios');
assert(same(quiet(@() MTLMatrix(V1,S1,V2,S2,INC1',INC2',el)),Mi,1e-12),'MTLMatrix: income vectors in the other orientation');
assert(same(quiet(@() MTLMatrix(V1,S1,W2,T2,INC1,J2',el)),closed(V1.*Fe,S1.*Fe,W2,T2),1e-6),'MTLMatrix element by element: incomes of the observed sites as a row');
assert(same(quiet(@() MTLMatrix(34,1.6,W2,T2,20,J2',el)),closed(34*(J2/20).^el,1.6*(J2/20).^el,W2,T2),1e-6),'MTLMatrix: one value transferred to a column of sites');
assert(same(quiet(@() MTLMatrix(V1,S1,30,2)),closed(V1,S1,30,2),1e-6),'MTLMatrix: a column of values transferred to one site');
Ms = quiet(@() MTLMatrix(V1,S1));
off = ~eye(4); C = closed(V1,S1,V1',S1');
assert(max(abs(Ms(off) - C(off))) < 1e-6,'MTLMatrix(v1,s1), transfers between different sites');
Vp = [100; 101; 102.3; 99.2]; Sp = [0.07; 0.06; 0.08; 0.05]; % standard errors of less than 0.1% of the values
Ms = quiet(@() MTLMatrix(Vp,Sp)); C = closed(Vp,Sp,Vp',Sp');
assert(max(abs(Ms(off) - C(off))) < 1e-6 && all(diag(Ms) == 0),'MTLMatrix with very precise estimates');

%% demo data: values stored with the package in 2016
D = load(fullfile(fileparts(fileparts(mfilename('fullpath'))),'BT_demo_data.mat'));
assert(same(TEMatrix(D.B1),(D.B1 - D.B1')./D.B1',1e-12),'demo data: transfer errors');
m = quiet(@() MTL([D.B1(1),D.B1(2)],diag([D.S1(1),D.S1(2)].^2)));
assert(abs(m - D.EQ1min_tosz(1,2)) < 1e-8,'demo data: stored TOSZ minimum tolerance level');

%% MTL, two one-sided convolutions tests (small number of draws to keep it fast)
Mx = [34 30]; Ex = diag([1.6 2].^2); no = 500; delta = 1e-2; m0 = closed(34,1.6,30,2);
[m,x] = quiet2(@() MTL(Mx,Ex,m0,1,no,delta));
rng(179424673); V = mvnrnd(Mx,Ex,no); V(V < 0) = 0;         % the draws MTL used
p = @(t) max(mean(mean((V(:,2) - t*Mx(2)) > V(:,1)')),mean(mean(V(:,1) > (V(:,2) + t*Mx(2))')));
eq = @(t) p(t) <= 0.05;                                      % equivalence at tolerance t
assert(eq(m) ~= eq(m - delta) || eq(m) ~= eq(m + delta),'TOSC: the result is at the boundary of the equivalence region');
assert(abs(m - m0) < 0.05,'TOSC close to TOSZ for normal distributions');
assert(abs(x - m/m0) < 1e-12,'TOSC: second output');

%% the observed mean must be positive (the search of the convolutions test would not end)
for tosc = [0 1]
    id = '';
    try
        quiet(@() MTL([5 -10],eye(2),0.1,tosc,200,1e-2));
    catch problem
        id = problem.identifier;
    end
    assert(strcmp(id,'MTL:nonPositiveMean'),'MTL with a non-positive observed mean');
end

%% NaN or Inf in the inputs and a negative step (the search of the convolutions test would not end)
assert(strcmp(errid(@() MTL([NaN 30],Ex)),'MTL:notFinite'),'MTL with a NaN mean');
assert(strcmp(errid(@() MTL([34 30],[NaN 0; 0 4])),'MTL:notFinite'),'MTL with a NaN variance');
assert(abs(quiet(@() MTL(Mx,[Ex(1,1) NaN; NaN Ex(2,2)])) - m0) < 1e-6,'the z-tests do not need the covariance: it may be NaN (not known)');
assert(abs(quiet(@() MTL(Mx,Ex,NaN)) - m0) < 1e-6,'MTL: a NaN starting value is replaced by the default one');
mn = quiet(@() MTL(Mx,Ex,NaN,1,no,delta));
assert(eq(mn) && ~eq(mn - delta),'TOSC from the default starting value: smallest equivalent value on the grid');
assert(strcmp(errid(@() MTL([Inf 30],Ex,0.3,1,no,delta)),'MTL:notFinite'),'TOSC with an infinite mean');
assert(strcmp(errid(@() MTL(Mx,Ex,0.3,1,no,-delta)),'MTL:delta'),'TOSC with a negative step');

%% the number of draws must be a positive integer (a negative one returned the starting value)
for wrong = [-5 2.5 NaN]
    assert(strcmp(errid(@() MTL(Mx,Ex,0.3,1,wrong,delta)),'MTL:draws'),'TOSC with a number of draws that is not a positive integer');
end

%% the line for lognormal WTP that the comments of MTL.m offer: the tolerance is a share of the observed mean WTP
src = strrep(fileread(which('MTL')),'% V = exp(V); M =','V = exp(V); M =');
src = strrep(strrep(src,'V(V(:,1)<0,1) = 0;',''),'V(V(:,2)<0,2) = 0;','');   % without the spike at zero
tdir = tempname; mkdir(tdir); cleanup = onCleanup(@() rmpathdir(tdir));
fid = fopen(fullfile(tdir,'MTL_lognormal.m'),'w'); fwrite(fid,src); fclose(fid); addpath(tdir);
Ml = [3 3.2]; El = diag([0.05 0.1].^2);                      % mean and variance of log(WTP)
m = quiet(@() MTL_lognormal(Ml,El,0.3,1,no,1e-3));
rng(179424673); V = exp(mvnrnd(Ml,El,no)); D = V(:,1) - V(:,2)';
p = @(t) max(mean(D(:) > t),mean(D(:) < -t));               % t in money
t = @(k) (m + k*1e-3)*exp(Ml(2) + El(2,2)/2);               % k steps from the result
assert((p(t(0)) <= 0.05) ~= (p(t(-1)) <= 0.05) || (p(t(0)) <= 0.05) ~= (p(t(1)) <= 0.05),'the lognormal variant of the convolutions test');
end

%% ------------------------------------------------------------------ helpers
function out = quiet(f) %#ok<INUSD>
[~,out] = evalc('f()');                                     % keeps the optimisation output off the screen
end

function [a,b] = quiet2(f) %#ok<INUSD>
[~,a,b] = evalc('f()');
end

function rmpathdir(folder)
rmpath(folder);
[~,~] = rmdir(folder,'s');
end

function id = errid(f) %#ok<INUSD>
id = '(no error)';                                          % identifier of the error that f() raises
try
    evalc('f()');
catch problem
    id = problem.identifier;
end
end
