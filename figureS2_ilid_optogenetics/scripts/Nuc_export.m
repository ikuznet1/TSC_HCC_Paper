a = 60/210;
b = 60/300;
c = 2;
d = 0.1;
syms nuc_tfe3(t) cyto_phos_tfe3(t) cyto_unphos_tfe3(t)
ode1 = diff(nuc_tfe3) == -a*nuc_tfe3;
ode2 = diff(cyto_phos_tfe3) == b * cyto_unphos_tfe3 - c*cyto_phos_tfe3-d*cyto_phos_tfe3;
ode3 = diff(cyto_unphos_tfe3) == a*nuc_tfe3 - b*cyto_unphos_tfe3+c*cyto_phos_tfe3;
odes = [ode1; ode2; ode3];

cond1 = nuc_tfe3(0) == 1;
cond2 = cyto_phos_tfe3(0) == 0;
cond3 = cyto_unphos_tfe3(0) == 0;
conds = [cond1; cond2;cond3];
sol = dsolve(odes,conds);
eSol = sol.cyto_phos_tfe3% / (sol.cyto_phos_tfe3 + sol.cyto_unphos_tfe3+sol.nuc_tfe3)

fplot(eSol,[0,60])