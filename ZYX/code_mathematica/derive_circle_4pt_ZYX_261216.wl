(* ::Package:: *)
(* Run at repository root with Wolfram 14.3.
   u=X+, v=X- (flat limit x+t,x-t). Orientation du ^ dv. Proper UV
   lengths are constant. All complex logs below are lifted from disjoint
   spacelike data. q is the Jacobi nome, not the Boltzmann factor q^2. *)
ClearAll["Global`*"];
target = FileNameJoin[{"data","stdm_circle_4pt","symbolic.json"}];
checks = <||>; failed = <||>; formulae = <||>; measurements = <||>;
show[e_] := ToString[e, InputForm, PageWidth->Infinity];
save[tag_,e_] := AssociateTo[formulae,tag->show[e]];
test[tag_,predicate_,details_] := Module[{ok=TrueQ[predicate]},
  AssociateTo[checks,tag->ok];
  If[!ok,AssociateTo[failed,tag->show[details]];Print["FAIL ",tag,": ",details]]];
zero[tag_,e_] := Module[{r=Simplify[Factor[Together[#]]]& /@ Flatten[{e}]},
  test[tag,AllTrue[r,TrueQ[#===0]&],r]];
digits[x_] := ToString[NumberForm[N[x,55],50,
  NumberFormat->(If[#3=="",#1,#1<>"e"<>#3]&)],OutputForm];
pair[x_] := <|"real"->digits[Re[x]],"imag"->digits[Im[x]]|>;

(* I. Stokes. In (u,v) the positive area density is exp(2 sigma)/2.
   omega=(S_u du-S_v dv)/2 and d omega= -S_uv du ^ dv.
   Its integral over the counterclockwise edges (V,V)->(U,V)->(U,U)
   gives S(U,V) - [S(V,V)+S(U,U)]/2. The remaining edge is C0
   traversed backwards. With a curved C0, use its increasing parameters
   u(y),v(y) to integrate the normal flux, with an overall minus sign. *)
sig = sigma[u,v]; area = Exp[2 sig]/2;
op[s_] := 4 Exp[-2 sig] D[s,u,v];
ric = -2 op[sig];
om[s_] := {D[s,u],-D[s,v]}/2;
curl[w_] := D[w[[2]],u]-D[w[[1]],v];
h = c (n-1/n)/24; kn=Cancel[2 h/(n-1)]; k1=Limit[kn,n->1];
zero["weight",{kn-c (1+1/n)/12,k1-c/6}];
zero["covariant_Stokes",curl[om[phi[u,v]]]+area op[phi[u,v]]/2];
zero["proper_Cauchy_flux",(2 (vp ju su-vm jv sv)+(vm-vp)(ju su+jv sv))/(vp+vm)
                         -(ju su-jv sv)];
zero["two_null_edges",(apex-left)/2-(right-apex)/2-(apex-(left+right)/2)];
base = kn sig + aa[u]+bb[v]+constant;
zero["bulk_only",curl[om[base]]-kn ric area/4];
save["area",area]; save["R",ric]; save["bulk_2form_coefficient",kn ric area/4];
save["Stokes_one_form_components",om[phi[u,v]]];

(* II. The equal-time MNZ branches have positive 0<d+-<L.
   A two-time minimum is an extra ansatz. Subtract the entire endpoint
   dressing before taking the real gap. The real part is log |sinh|;
   the real expressions here represent the equal-time sheet only. *)
dress=k1 (sig+sigma0-loga0-loga1+2 Log[beta/Pi]);
kk=Pi/beta;
ld[z_] := Log[Sinh[kk z]];
lw[z_] := Log[Sinh[kk (len-z)]];
direct = dress+k1 (ld[u]+ld[v]);
wrapped = dress+k1 (lw[u]+lw[v])+c Pi len/(3 beta);
oneGap[z_] := k1 (lw[z]-ld[z]+kk len);
zero["BTZ_separation",{wrapped-direct-oneGap[u]-oneGap[v],
  D[wrapped-direct,u,v],D[wrapped-direct,loga1],D[wrapped-direct,loga0]}];
save["BTZ_equal_time_gap",oneGap[u]+oneGap[v]];
(* qL=exp(k L), qd=exp(k d), solve sinh(k d)=exp(k L) sinh(k L-k d). *)
zero["BTZ_threshold_polynomial",qd ((qd-1/qd)-qL (qL/qd-qd/qL))-(2 qd^2-qL^2-1)];
save["BTZ_threshold_equal_chiral_gaps",Log[(1+Exp[2 kk len])/2]/(2 kk)];

(* III. Piecewise S = base + H(-gap) deltaS. The imaginary part of
   deltaS can jump across characteristic cuts. First differentiate at
   finite regulator, then take transverse limits. The primitive pot is
   defined for complex chiral terms on the same continued sheet.
   Do not identify deltaS with gap at a phase discontinuity. *)
gap=f[u]+g[v]; jump=j[u]+k[v]; deltaS=gap+I jump;
pot=(f[u]-g[v]+I (j[u]-k[v]))/2;
gu=D[gap,u]; gv=D[gap,v]; ju1=D[jump,u]; jv1=D[jump,v];
zero["chiral_gap_primitive",om[deltaS]-{D[pot,u],D[pot,v]}];
(* Coefficients of H(-gap), DiracDelta(gap) and DiracDelta'(gap).
   A formal step hminus(d) has derivative -delta(d). This avoids
   assumptions about discontinuous special functions in Simplify. *)
raw=Expand[-D[hminus[gap] deltaS,u,v]/.
 {hminus'[gap]->-dd,hminus''[gap]->-ddp}];
zero["raw_delta_prime",raw-dd (gu D[deltaS,v]+gv D[deltaS,u])-ddp gu gv deltaS];
(* gap delta'= -delta, gap delta=0 as pullbacks by a submersion. *)
reduced = raw - (ddp gap+dd)gu gv;
flux={I jump impulse[gap] gv/2,I jump impulse[gap] gu/2};
div=(D[flux[[1]],u]+D[flux[[2]],v])/.{impulse[gap]->dd,impulse'[gap]->ddp};
slope=dd (gu gv + I (ju1 gv + jv1 gu)/2);
zero["slope_plus_phase_divergence",reduced-div-slope];
save["seam_density_dd_is_delta_ddp_is_delta_prime",Expand[reduced]];
save["phase_boundary_one_form",{-I jump gu,I jump gv}/2];
(* Along gamma use tangent (gv,-gu) oriented so that D increases
   through the positive boundary at its exit. The flat coarea element
   ds_E/|grad_E gap| cancels the speed of this tangent. *)
zero["coarea_to_potential",om[deltaS].{gv,-gu}-(slope/.dd->1)];
zero["d_gap_on_seam",{gu,gv}.{gv,-gu}];
(* Metric formulation for non-null seam:
   (1/2)delta(gap) g^{-1}(d gap,d deltaS) dA_g, or the directed normal
   slope difference times |ds_g|/2. At a null point use coarea. *)
ginv=2 Exp[-2 sig] {{0,1},{1,0}};
zero["covariant_line_density",area {gu,gv}.ginv.{D[deltaS,u],D[deltaS,v]}/2
      -(slope/.dd->1)];
(* Independent boundary proof. Pull back H(-gap) d pot and integrate
   by parts around the closed boundary. On a simple crossing with tangent
   (a,b), the result is pot sign(dgap/ds). Also pull back the impulse
   from differentiating H in omega. Sum the following weight over
   ALL crossings. This covers multiple disjoint components as well. *)
aD=a gu+b gv;
weight[a_,b_]:=(pot (a gu+b gv)+I jump (b gv-a gu)/2)/Abs[a gu+b gv];
zero["boundary_IBP",
  ((D[hminus[gap] pot,u] a+D[hminus[gap] pot,v] b)/.hminus'[gap]->-dd)
   - hminus[gap] om[deltaS].{a,b}+dd pot aD];
zero["base_flux_including_jump",
  (2 om[hminus[gap] deltaS].{1,1}/.hminus'[gap]->-dd)
   - 2 hminus[gap] om[deltaS].{1,1}+dd (gu-gv) deltaS];
sdir[z_] := z/Abs[z];
edge=<|"v=V"->{1,0},"u=U"->{0,1},"u=v"->{-1,-1}|>;
coeff=<|"v=V"->-sdir[gu],"u=U"->sdir[gv],"u=v"->(gu-gv)/Abs[gu+gv]|>;
Do[With[{e=edge[key]},
 zero["crossing_"<>key,weight@@e-pot sdir[e.{gu,gv}]-I jump coeff[key]/2];
 save["boundary_"<>key,weight@@e]],{key,Keys[edge]}];
(* For each endpoint use its own local gu,gv,pot,J. Take dD/ds negative
   at entry into D<0 and positive at exit. Keep signs if the same side
   is crossed twice. A closed component contributes no endpoint term. *)
(* Replace local functions after evaluating each endpoint. *)
rename[ex_,id_]:=ex/.{gu->du[id],gv->dv[id],f[u]->ff[id],g[v]->gg[id],
                       j[u]->jp[id],k[v]->jm[id]};
Do[With[{e1=edge[q1],e2=edge[q2]},
 zero["segment_"<>q1<>"_to_"<>q2,
  rename[weight@@e1-pot sdir[e1.{gu,gv}]-pot,-1]+
  rename[weight@@e2-pot sdir[e2.{gu,gv}]+pot,1]-
  (rename[pot+I jump coeff[q2]/2,1]-rename[pot-I jump coeff[q1]/2,-1])]],
  {q1,Keys[edge]},{q2,Keys[edge]}];
save["CCW_crossing_weight",weight[a,b]];
save["directed_complex_potential",pot];
(* A concrete nonzero jump test, D=u-v-d, 0<d<U-V, J constant:
   both base tips are on branch II, apex on I, no base impulse.
   The seam crosses v=V and u=U. *)
toyP[x_,y_]:=(x+y-d+I j0)/2;
toyLine=toyP[bot+d,bot]-toyP[top,top-d]-I j0;
toyCauchy=0-(-d+I j0+(top-bot));
zero["toy_complex_Stokes",toyLine-toyCauchy];
save["toy_D_equals_u_minus_v_minus_d",Expand[toyLine]];
Print["Stokes, covariant jump, endpoint topologies checked."];

(* IV. The two-saddle log-sum at multiplier rN>0. If the entropies
   include c, use rN=n-1 physically, or rN=c(n-1) multiplying S/c.
   Derive the kernel on a zero-free logarithmic patch. *)
smooth=-Log[Exp[-rN sa]+Exp[-rN (sa+z)]]/rN;
zero["logsum_shift",D[smooth,sa]-1];
ker=rN Sech[rN z/2]^2/4;
zero["logsum_kernel",TrigToExp[-D[smooth,{z,2}]-ker]/.Power[E,ex_]:>Exp[Expand[ex]]];
zero["kernel_primitive",TrigToExp[D[Tanh[rN z/2]/2,z]-ker]];
zero["kernel_mass",Limit[Tanh[z/2]/2,z->Infinity]-Limit[Tanh[z/2]/2,z->-Infinity]-1];
firstMoment[z_] := z Tanh[z/2]/2-Log[Cosh[z/2]];
zero["scaled_absolute_moment",{TrigToExp[D[firstMoment[z],z]-z Sech[z/2]^2/4],
 Limit[firstMoment[z],z->Infinity]-firstMoment[0]-Log[2]}];
(* For real gap, coarea L(z) Lipschitz near zero, bound the near
   difference by Lip(L) times 2 log(2)/rN. Tails decay exponentially.
   For constant phase difference Pi, odd integer rN has an exact zero,
   even rN gives a real function and cannot reproduce an i Pi step. *)
zero["complex_zero_counterexample",{1+Exp[-I Pi 21],Exp[-I Pi 20]-1}];
save["smooth_additional_density",ker D[deltaS,u] D[deltaS,v]/.z->deltaS];
save["real_smoothing_first_absolute_moment",2 Log[2]/rN];
save["real_soft_min_uniform_error_bound",Log[2]/rN];

(* V. Independent endpoint wave operators and sequential reconstruction.
   In particular the difference 1-C3 C4 is not generally (1-C3)+(1-C4).
   For the compensated product, same-time pair terms are separately
   chiral in either coordinate on each fixed branch. *)
logG=lg[etaP[u],etaM[v]];
s4=base-logG/(n-1);
cross=etaP'[u] etaM'[v] Derivative[1,1][lg][etaP[u],etaM[v]]/(n-1);
zero["general_wave",op[s4]+kn ric/2+4 Exp[-2 sig] cross];
zero["Weyl_invariant_density",curl[om[s4]]-kn ric area/4-cross];
zero["Weyl_shift_after_subtraction",D[(curl[om[s4]]-kn ric area/4)/.
 sigma->Function[{x,y},sigma[x,y]+rhoAmp bump[x,y]],rhoAmp]];
zero["compensation",op[s4+logG/(n-1)]+kn ric/2];
save["4pt_wave",op[s4]];
save["4pt_integrated_excess_density",cross];
pair34=kn (sigma3[u3,v3]+sig+lp[u3,u]+lm[v3,v])+fixed;
zero["two_endpoint_separability",{D[pair34,u,v]-kn D[sig,u,v],
 D[pair34,u3,v3]-kn D[sigma3[u3,v3],u3,v3],D[pair34,u,v,u3,v3]}];
zero["sequential_reconstruction",{1-c3 c4-((1-c3)+c3 (1-c4)),
 1-c3 c4-((1-c4)+c4 (1-c3)),
 (ss34-(ss34-k3 r3/4-k4 r4/4))-(k3 r3+k4 r4)/4}];
(* Exact Cauchy action on an arbitrary function of two plus or two
   minus variables. The integral of the normal derivative is the
   corresponding endpoint difference by the fundamental theorem of
   calculus. Keep proper lengths fixed, and regulate any coincidence
   before operating. For a general monotone base u(y),v(y), the same
   difference follows by substitution on the matching base segment. *)
ct[expr_,var_,lo_,hi_,chiralSign_] := Module[{l=expr/.var->lo,r=expr/.var->hi},
  Expand[(l+r+chiralSign (r-l))/2]];
Do[With[{sgn=chi,hh=bilocal[y3,y4],e3=If[chi==1,r3p,l3p],e4=If[chi==1,r4p,l4p]},
  zero["Cauchy_two_chiral_arguments_"<>show[chi],{
    ct[ct[hh,y3,l3p,r3p,sgn],y4,l4p,r4p,sgn]-bilocal[e3,e4],
    ct[ct[hh,y4,l4p,r4p,sgn],y3,l3p,r3p,sgn]-bilocal[e3,e4],
    ct[fixed,y3,l3p,r3p,sgn]-fixed}]],{chi,{-1,1}}];
(* Jet decomposition in the two independent slot variables. The only
   unmixed source in slot i is kn sigma_i. On that summand write ciSigma
   for the actual Cauchy integral. The other operator acts as identity. *)
sBoth = fixed+kn (sigmaTip3+sigmaTip4+bilocal[r3p,r4p]+bilocalM[l3p,l4p]);
cBoth = fixed+kn (ciSigma3+ciSigma4+
 ct[ct[bilocal[y3,y4],y4,l4p,r4p,1],y3,l3p,r3p,1]+
 ct[ct[bilocalM[y3,y4],y3,l3p,r3p,-1],y4,l4p,r4p,-1]);
zero["double_endpoint_Stokes",((sBoth-cBoth)/.
 {ciSigma3->sigmaTip3-curvArea3/4,ciSigma4->sigmaTip4-curvArea4/4})-
 kn (curvArea3+curvArea4)/4];
save["compensated_both_endpoints",kn (curvArea3+curvArea4)/4];
(* A single interval switching branch keeps its own crease in the sum. *)
zero["marginal_crease_survives",raw4+(curv+crease0+crease1-raw4)-curv-crease0-crease1];

(* VI. Multiplicative identities hold for regulated complex coordinates.
   To lift logs use the sum/difference of individual chord logs. *)
ch[xx_,yy_]:=Sinh[xx-yy];
aa12=ch[x2,x1] ch[x4,x3]; bb13=ch[x3,x1] ch[x4,x2]; cc14=ch[x4,x1] ch[x3,x2];
zero["thermal_Pluecker",TrigToExp[bb13-aa12-cc14]];
zero["plane_map",TrigToExp[Exp[x1+x2] 2 ch[x2,x1]-(Exp[2 x2]-Exp[2 x1])]];
zero["Dirac_factorization",D[-kn (Log[1-etaP[u]]+Log[1-etaM[v]]),u,v]];
zero["Dirac_coefficient",2 h-(n-1) kn];
(* For a future cross pair, the + chord approaches the negative
   real axis from above when negative; the - chord approaches it
   from below. The phases cancel for two negative chords. *)
zero["Wightman_chord_side",ComplexExpand[{
 Im[Sinh[xx+I eps]]-Cosh[xx] Sin[eps],
 Im[Sinh[xx-I eps]]+Cosh[xx] Sin[eps]}]];
phaseRule=chi31+chi42-chi41-chi32;
(* At early 0,1 and late 1/10,6/5, t=1/2, just the two
   same-side separations are timelike. At t=2 all four are. *)
phaseExample[t_] := Boole[t>1/10]+Boole[t>1/5]-Boole[t>6/5]-Boole[t>9/10];
zero["Dirac_signed_plateau_example",{phaseExample[1/2]-2,phaseExample[2]}];
save["Dirac_ImS_over_PiK",phaseRule];
(* Equal positive lengths with left-end separation z in units beta/Pi. *)
etaZ=Sinh[ell]^2/Sinh[z]^2;
zero["disjoint_limits",{Limit[etaZ,z->Infinity],Limit[etaZ,z->ell]-1,
 Limit[z^2 etaZ,z->0]-Sinh[ell]^2}];
save["equal_length_cross_ratio",etaZ];
zero["pairing_ratios",{Together[(aa/bb)/(1-aa/bb)-aa/(bb-aa)],
 (aa/bb-aa/(bb-aa))/.{aa->3,bb->4} // (# + 9/4 &)}];
save["I_14_23_chiral_before_selection",k1 (Log[eta]-Log[1-eta])];
save["I_13_24_chiral_before_selection",k1 Log[eta]];
Print["Smoothing, four-point operators and chord identities checked."];

(* VII. The compact scalar. CCT 0905.2069 (55) is an intermediate
   classical sum. (61)-(62) give the theta formula, with a square for
   two real fields. (67) starts the small-x expansion. The physical
   n=2 ratio for one real scalar at independent x,y follows by using the
   torus partition function (MAP 2502.12240v2 (40)) divided by the
   unprojected Dirac result. Momentum lattice from Headrick, Lawrence &
   Roberts 1209.2428 (3.11)-(3.12), (C.2)-(C.3). MAP x is 1-eta.
   Simultaneously exchange both cycles to use x=eta+, y=eta-.
   x,y here are in (0,1), continued only inside an analytic patch.
   Fractional powers elsewhere mean Exp[logq exponent] on the lifted
   sheet. Analytic continuation of a diagonal restriction alone is
   underdetermined in two variables. *)
pl[m_,w_,r_] := (m/Sqrt[r]+w Sqrt[r])^2/2;
pr[m_,w_,r_] := (m/Sqrt[r]-w Sqrt[r])^2/2;
zero["lattice_diagonal_and_spin",{pl[m,w,r]+pr[m,w,r]-m^2/r-r w^2,
 pl[m,w,r]-pr[m,w,r]-2 m w}];
zero["T_duality",FullSimplify[{pl[m,w,r]-pl[w,m,1/r],
 pr[m,w,r]-pr[w,m,1/r]},r>0]];
(* logs of Jacobi nomes. d log q/dx = pi^2/(4 x(1-x) K(x)^2)
   from the Legendre relation. *)
tq[x_] := -Pi EllipticK[1-x]/EllipticK[x];
dq[x_] := Pi^2/(4 x (1-x) EllipticK[x]^2);
leg=EllipticE[x] EllipticK[1-x]+EllipticK[x] EllipticE[1-x]-
 EllipticK[x] EllipticK[1-x]-Pi/2;
zero["nome_derivative_mod_Legendre",D[tq[x],x]-dq[x]-Pi leg/(2 x (1-x) EllipticK[x]^2)];
zero["MAP_modular_S",tq[x] tq[1-x]-Pi^2];
(* MAP (40): chiral power -1/24 of x_MAP/(1-x_MAP)^2. The Dirac
   partition contributes (16/[x_MAP (1-x_MAP)])^(1/12) per chirality. *)
zero["MAP_Dirac_normalization",{
 -1/24-1/12+1/8,2/24-1/12, 2 (4/12)-2/3}];
latt=zz[qx[x],qy[y]];
zero["mixed_as_covariance",D[Log[latt/(denP[x] denM[y])],x,y]-
 qx'[x] qy'[y] (Derivative[1,1][zz][qx[x],qy[y]]/latt-
 Derivative[1,0][zz][qx[x],qy[y]] Derivative[0,1][zz][qx[x],qy[y]]/latt^2)];
save["log_nome",tq[x]];
save["lattice_weight",Exp[lqP pl[m,w,r]+lqM pr[m,w,r]]];
save["mixed_log_G2",dq[x] dq[y] (meanLR-meanL meanR)];
save["G2",f2[x,y,r] ((1-x) (1-y))^(-1/8)];
(* r=1: m+w,m-w have matching parity. Separating the even-even
   and odd-odd towers gives theta3(q^2) theta3(p^2) + theta2(q^2)
   theta2(p^2). Jacobi duplication gives their ratios to theta3(q)
   as sqrt[(1 +/- sqrt(1-x))/2]. *)
zero["parity_split",{pl[a+b,a-b,1]-2 a^2,pr[a+b,a-b,1]-2 b^2,
 pl[a+b+1,a-b,1]-2 (a+1/2)^2,pr[a+b+1,a-b,1]-2 (b+1/2)^2}];
zero["duplication_trigonometric_reduction",TrigReduce[{
 Cos[alpha/2]^2-(1+Cos[alpha])/2,Sin[alpha/2]^2-(1-Cos[alpha])/2,
 Cos[alpha/2] Cos[beta/2]+Sin[alpha/2] Sin[beta/2]-Cos[(alpha-beta)/2]}]];
self[x_,y_] := Cos[(ArcSin[Sqrt[x]]-ArcSin[Sqrt[y]])/2];
selfmix=FullSimplify[D[Log[self[x,y]],x,y],0<x<1&&0<y<1];
zero["selfdual_diagonal_value",self[x,x]-1];
zero["selfdual_nonzero_mixed",FullSimplify[(selfmix/.y->x)-1/(16 x (1-x)),0<x<1]];
selfDiff[a_,b_]:=selfmix/.{x->a,y->b};
save["F2_r1",self[x,y]];save["mixed_r1",selfmix];
save["mixed_r1_at_half",(selfmix/.{x->1/2,y->1/2})];
(* Small x diagonal, q=t^6=x/16+O(x^2). Modes m>=3 cannot
   contribute through order t^6 for the four listed radii. *)
thTrunc[r_] := 1+2 Sum[t^(6 r m^2),{m,1,2}];
Do[With[{se=Series[thTrunc[r] thTrunc[1/r]/thTrunc[1]^2,{t,0,6}]},
 save["diagonal_F2_t_series_r="<>show[r],se];
 zero["diagonal_leading_r="<>show[r],If[r==1,Normal[se]-1,
  Normal[Series[Normal[se],{t,0,6 Min[r,1/r]}]]-1-2 t^(6 Min[r,1/r])]]],
 {r,{1,1/2,2,3}}];
(* At r=1 and x,y=O(s) with fixed positive ratio. *)
zero["small_selfdual",Normal[Series[self[s^2 a^2,s^2 b^2],{s,0,2}]] /.
 {Sqrt[a^2]->a,Sqrt[b^2]->b} // (FullSimplify[#-1+s^2 (a-b)^2/8,a>0&&b>0]&)];
save["off_diagonal_leading_r_not_1",1+2 (x y/256)^(Min[r,1/r]/2)];

(* VIII. Direct two-dimensional lattice evaluation with guard digits.
   exp(lqP p_L^2+lqM p_R^2) determines the value and the mixed moment.
   Positive real and nearby complex fixtures avoid any choice of cut.
   Independent comparisons to theta, hypergeometric and trigonometric
   expressions, including a re-sum after simultaneous cycle exchange. *)
prec=90;
theta[q_] := EllipticTheta[3,0,q];
ff[x_] := Hypergeometric2F1[1/2,1/2,1,x];
cct[x_,r_] := theta[Exp[r tq[x]]] theta[Exp[tq[x]/r]]/ff[x];
sumData[x_,y_,r_,bound_]:=Module[{logs,terms,moms,vec,den},
 logs=N[{tq[x],tq[y]},prec];
 den=Times@@(theta/@Exp[logs]);
 terms=Flatten[Table[
   vec=N[{pl[m,w,r],pr[m,w,r]},prec];
   Exp[logs.vec] {1,vec[[1]],vec[[2]],Times@@vec},
   {m,-bound,bound},{w,-bound,bound}],1];
 moms=Total[terms];
 {moms[[1]]/den,N[dq[x] dq[y],prec] (moms[[4]]/moms[[1]]-
    moms[[2]] moms[[3]]/moms[[1]]^2)}];
measure[x_,y_,r_] := Module[{name,lat,small,coarse,dual,diag,sd,err=<||>,val},
 name=show[{x,y,r}];
 lat=sumData[x,y,r,16];coarse=sumData[x,y,r,14];
 small=sumData[x,y,r,11];dual=sumData[1-x,1-y,r,16];
 AssociateTo[err,{"cutoff_11_to_16"->Max[Abs[lat-small]], "cutoff_14_to_16"->Max[Abs[lat-coarse]],
  "S_transformation"->Max[Abs[lat-dual]],
  "theta3_squared_minus_hypergeometric"->Abs[theta[Exp[N[tq[x],prec]]]^2-N[ff[x],prec]]}];
 If[x===y,diag=cct[N[x,prec],r];AssociateTo[err,"CCT_real_scalar"->Abs[lat[[1]]-diag]]];
 If[r==1,sd=N[{self[x,y],selfDiff[x,y]},prec];
  AssociateTo[err,"selfdual_value_and_mixed"->Max[Abs[lat-sd]]]];
 val=<|"F2"->pair[lat[[1]]],"dxy_log_G2"->pair[lat[[2]]],
 "absolute_errors"->Map[digits,err]|>;
 AssociateTo[measurements,name->val];
 test["lattice_"<>name,Length[err]==4+Boole[x===y]+Boole[r==1]&&Max[Values[err]]<10^-48&&Abs[lat[[2]]]>10^-5,val]];
Do[measure[1/2,1/2,r];measure[1/3,3/5,r],{r,{1/2,1,2,3}}];
measure[1/3+I/100,3/5-I/200,1];
Print["Compact boson lattice checked."];

test["all_theta_samples",Length[measurements]==9,Length[measurements]];
notes=<|
 "orientation"->"u=X+, v=X-. Boundary (V,V)->(U,V)->(U,U)->(V,V). Positive du dv. The base flux integral includes the distributional derivative of the selected complex branch.",
 "line"->"Use S=A+H(-D)(D+iJ), D=f(u)+g(v), J=j(u)+k(v). Add the directed potential at each positive D crossing and subtract it at each negative crossing. Add i J/2 times the listed boundary coefficient there. Smooth transverse arcs may be subdivided. A cut through an arc contributes the lifted jump to the primitive. Assume no tangency, vertex, tie region, or coincident lightcone on the clipping boundary.",
 "line_orientation"->"Equivalently orient a seam with tangent (D_v,-D_u) and take the exit minus entry potential. The phase boundary one-form is multiplied by DiracDelta(D).",
 "smooth"->"Real gap or factored common phase, regular transverse level. By coarea the extra integral averages the weighted level integral against the normalized sech^2 kernel. A locally Lipschitz level integral has error bounded by its Lipschitz constant times 2 log(2)/rN plus exponential tails. A complex phase mismatch can cause zeros or lose the jump. At J=pi odd rN has an exact zero, even rN gives a real logarithm. The large parameter c(n-1) multiplies S/c. A fixed-c replica limit alone does not select a minimum.",
 "marginals"->"Compensation is algebraic on the same sheet with matched UV cutoffs. The remaining marginal entropies give pure curvature when each has chiral smooth nonlocal terms. A torus marginal or a switching single interval can leave a source.",
 "holography"->"For twist, anti-twist, twist, anti-twist, eta/(1-eta) pairs (14)(23). (13)(24) would yield eta. Both are conditional comparisons. Two-time min Re and a winding prescription require additional physical assumptions.",
 "Dirac"->"chi_jk is 1 for a future timelike cross pair and 0 outside. On the specified (+i eps,-i eps) sheet the signed combination can be positive. The coincident equal-length limit diverges as inverse squared separation while adjacency gives eta=1.",
 "scalar"->"One compact real scalar. x=eta+, y=eta-, r=eta_Lut. The diagonal result F2(x,x;1)=1 does not constrain the independent mixed derivative to vanish. Small-ratio expansions assume fixed x/y>0 and q=t^6=x/16+O(x^2) on the diagonal. In the covariance L,R denote squared momenta. Numerical lattice tests are local on the sheet continued from 0<x,y<1. Errors formatted as 0.e-N are indistinguishable from zero at the indicated absolute precision.",
 "references"->{"https://arxiv.org/pdf/0905.2069#page=13 (61),(62) and (67)",
 "https://arxiv.org/pdf/1209.2428#page=16 (3.11)-(3.12) and App. C (C.3)",
 "https://arxiv.org/abs/2502.12240v2 (40), x_MAP=1-eta",
 "https://arxiv.org/abs/2508.05158v1 Appendix A, distinct timelike ordering",
 "https://arxiv.org/abs/2612.12873v1 (3.56),(3.62), equal-time only"}|>;
result=<|"version"->$Version,"pass"->(Length[failed]==0),
 "test_count"->Length[checks],"checks"->checks,"failures"->failed,
 "formulae"->formulae,"theta_precision"->prec,
 "theta_samples_x_y_r"->measurements,"scope"->notes|>;
If[Export[target,result,"RawJSON"]===$Failed,Exit[2]];
Print[Length[checks]-Length[failed],"/",Length[checks]," checks passed. ",target];
If[Length[failed]>0,Exit[1]];
