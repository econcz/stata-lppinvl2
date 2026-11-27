* CERTIFICATION FILE for lppinvl2 2.0.0
* (reference values computed with pylppinv 5.0.0 at alpha = 1)
version 15.1
clear all
set more off

matrix Aub = ( ///
    0.03419276725318417, 1.3597475403099617, 1.2247210785859324, ///
    -0.5103070767876675, -0.2979695111064471 \  ///
    -0.5273841930334252, 0.5697263575719601, -0.056064439045617594, ///
    0.7468856162565439, -1.8473247989741095 \  ///
    1.5665487746995206, -0.09643216015562055, 0.6803784532741461, ///
    -0.13656633397682774, -0.3790985670748533)
matrix bub = (1.4631101585975868 \ 1.824513527530113 \ 0.7974701293065485)
matrix Aeq = ( ///
    -0.15278617857019708, 0.685698610809258, -0.8703406419471712, ///
    -1.5143835037313955, 0.39498186274953 \  ///
    -0.6705658236878794, -1.9203405901180286, -0.8140536639453595, ///
    -0.467597558892747, -1.1932024774322612)
matrix beq = (-1.4924638840630338 \ 0.03663782694480509)
matrix bub2 = (1.4631101585975868 \ . \ 0.7974701293065485)

* nonneg
quietly lppinvl2 nonneg, aub(Aub) bub(bub) aeq(Aeq) beq(beq)
matrix x_ref = (0.0 \ 0.0 \ 0.0 \ 0.8929245923043385 \ 0.0)
assert mreldif(e(x), x_ref) < 1e-7
matrix z_ref = (0.0 \ 0.0 \ 0.0 \ 0.8929245923043385 \ 0.0 \  ///
    1.9187758970882336 \ 1.1576009931362643 \ 0.9194135673953046)
assert mreldif(e(z), z_ref) < 1e-7
assert e(rank) == 5

* free_bounded
quietly lppinvl2 free, aub(Aub) bub(bub) aeq(Aeq) beq(beq) lowerbound(-1) ///
    upperbound(2)
matrix x_ref = (-0.012217085521187825 \ 0.04999467405900994 \  ///
    0.7570143519360623 \ 0.37417327062791217 \ -0.7674012591611853)
assert mreldif(e(x), x_ref) < 1e-7
matrix z_ref = (-0.012217085521187825 \ 0.04999467405900994 \  ///
    0.7570143519360623 \ 0.37417327062791217 \ -0.7674012591611853 \  ///
    0.4306974158023046 \ 0.13492472055037277 \ 0.06655238432169287)
assert mreldif(e(z), z_ref) < 1e-7
assert e(rank) == 5

* infinite_row
quietly lppinvl2 nonneg, aub(Aub) bub(bub2) aeq(Aeq) beq(beq)
matrix x_ref = (0.0 \ 0.0 \ 0.0 \ 0.8929245923043392 \ 0.0)
assert mreldif(e(x), x_ref) < 1e-7
matrix z_ref = (0.0 \ 0.0 \ 0.0 \ 0.8929245923043392 \ 0.0 \  ///
    1.9187758970882334 \ 0.9194135673953046)
assert mreldif(e(z), z_ref) < 1e-7
assert e(rank) == 4

* corr (the norm changes are vectors) and errors (an unknown option)
matrix A5 = (1, 2 \ 2, 1)
matrix b5 = (5 \ 4)
quietly lppinvl2 nonneg, aeq(A5) beq(b5)
matrix x_ref = e(x)
quietly estat corr
assert colsof(e(rmsa_dx)) == 1 & mreldif(e(x), x_ref) == 0
capture lppinvl2 nonneg, aeq(A5) beq(b5) auditbogus
assert _rc == 198

* one_column (bounded, with the non-negativity of nonneg)
matrix A6 = (2 \ 2)
matrix b6 = (2 \ 2)
quietly lppinvl2 nonneg, aeq(A6) beq(b6)
assert abs(el(e(x), 1, 1) - 1) < 1e-12
di as res _n "lppinvl2: all certification checks passed"
