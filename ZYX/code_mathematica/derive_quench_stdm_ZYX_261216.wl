(* ::Package:: *)
(* STDM, thermal line, v2. Run from the project root.
   /usr/local/bin/wolframscript -file src/stdm_curved_2dcft/derive_quench_stdm.wl
   All checks are exact. In this script w denotes bar v, b is a base time.
   t increases toward the future, x increases to the right, X^- = x-t in flat space.
   Assume smooth post-quench coefficients, v+w>0, complete characteristics on
   the caps, J+ and J- positive. Base data at t=0 are right limits. We do not
   integrate any distributional curvature across the quench. *)
ClearAll["Global`*"];
out = FileNameJoin[{"data","stdm_curved_2dcft","symbolic.json"}];
checks = <||>; expressions = <||>; failures = <||>;
show[e_] := ToString[e, InputForm, PageWidth -> Infinity];
save[key_String,e_] := AssociateTo[expressions, key -> show[e]];
zero[key_String,e_] := Module[{dif,ok},
  dif = FullSimplify[Factor[Together[#]]]& /@ Flatten[{e}];
  ok = AllTrue[dif, SameQ[#,0]&];
  AssociateTo[checks, key -> ok];
  If[!ok, AssociateTo[failures, key -> show[dif]]; Print["FAILED ",key," ",dif]]];

(* 1. Operator and regulator normalization.
   Let P_A cycle n replicas at a common UV regulator. With A0 including aux,
   P_A0(t0)=P_all P_R0(t0)^(-1) where R0 is the physical right half-line.
   P_all commutes with the replicated unitary and fixes <TFD|^tensor n.
   Hence the ordered moment <P_A0(t0) P_R1(t1)> is exactly
   Tr[rho_beta^tensor n P_R0(t0)^(-1) P_R1(t1)]. The two right defects
   cancel at infinity for the infinite-line limit with no remote boundary.
   The remaining endpoints are anti-twist then twist. The initial density
   matrix is normalized, the same scalar term on an SK leg and its reverse
   cancels in U^dagger P U. This uses the local replica defect and the CFT
   primary transformation law as physical input, not a bulk Wick rotation.

   arXiv:2612.12873v1 (A.29-30, A.35-36, A.42-43), source lines 2418-30,
   2462-72, 2517-35. In the x frame the proper factor is a^Delta exp(-Delta rho).
   Heisenberg transport of the dressed scalar supplies J+^h J-^h.
   In the X frame their product is (a exp(-sigma))^Delta. Use exactly once. *)
h = c (n - 1/n)/24; dim = 2 h; k = Cancel[dim/(n-1)]; kEE = Limit[k,n->1];
zero["replica", {k - c (1+1/n)/12, kEE - c/6, dim /. n->1}];
(* lj are real logarithms of positive Jacobians and la are log proper cutoffs. *)
s0 = r0 - (ljp0+ljm0)/2; s1 = r1 - (ljp1+ljm1)/2;
logDress = dim (la0+la1-r0-r1) + h (ljp0+ljm0+ljp1+ljm1);
zero["proper_dressing",logDress-dim (la0+la1-s0-s1)];
(* Thermal cylinder to plane map Z=exp(2 Pi X/beta). Each primary pair
   contributes (sqrt[Z'0 Z'1]/(Z1-Z0))^(2h), continued from positive d.
   The check below is for d>0 before the continuation. *)
zeta[u_] := Exp[2 Pi u/beta];
zero["thermal_map", Exp[Pi (u0+u1)/beta] 2 Pi/beta Sinh[Pi (u1-u0)/beta]
                    - Pi/beta (zeta[u1]-zeta[u0]) // TrigToExp];
chiral[d_,sg_] := Log[Sinh[Pi (d+sg I eps)/beta]];
logDen = 2 Log[beta/Pi]+chiral[dp,1]+chiral[dm,-1];
(* Real, position independent b(n)>0 near n=1, b(1)=1. Log on the
   replica-continuous sheet, never principal Log[Exp[continuedLogM]]. *)
logMoment = logb[n]+logDress-dim logDen;
entropy = logb[n]/(1-n)+k (logDen-la0-la1+s0+s1);
zero["moment_to_entropy",logMoment-(1-n) entropy];
save["log_M_n",logMoment]; save["S_n",entropy];
(* Assume log b(n) analytic at 1. *)
vn = Limit[entropy /. logb[n] -> lb1 (n-1)+lb2 (n-1)^2, n->1];
save["S_vN_with_lb1_derivative_log_b_at_1",vn];
(* MNZ (3.56-57), same universal normalization. For x1>x0 at equal t
   d+ and d- are both positive. The line uses the connected L->infinity
   limit of (3.62), not the general torus two-point function. *)
equal = vn /. {r0->0,r1->0,la0->la,la1->la,eps->0,lb1->0};
mnzCor = c/3 (Log[beta/Pi]-la) + c/6 (Log[Sinh[Pi dp/beta]]+Log[Sinh[Pi dm/beta]]);
mnzJac = -c/12 (ljp0+ljm0+ljp1+ljm1);
zero["MNZ_3.56_3.57_line",equal-mnzCor-mnzJac];
save["equal_time",equal];
(* arXiv:2402.00268v2 (19), earlier argument unprimed, u=t-x, v=t+x.
   Both sinh factors have a minus sign relative to our differences.
   Their product has the same continuation, fixed from spacelike data. *)
ghz = Sinh[Pi (-dt-dx-I eps)/beta] Sinh[Pi (dt-dx+I eps)/beta];
zero["GHZ_19_flat_product",ghz-Sinh[Pi (dx+dt+I eps)/beta] Sinh[Pi (dx-dt-I eps)/beta]];
Print["Thermal primary and cutoffs done."];

(* 2. Original metric, Christoffel symbols, Riemann and scalar contraction.
   R^i{}_{jkl}=partial_k Gamma^i_lj - partial_l Gamma^i_kj + ...
   Define lapse N=e^rho lapse0, shift shift0, sqrt gamma=e^rho. *)
coords = {t,x}; vp = v[t,x]; vm = w[t,x]; rr = rho[t,x];
lapse0 = (vp+vm)/2; shift0 = (vp-vm)/2;
g = Exp[2 rr] {{-vp vm,shift0},{shift0,1}};
det = Factor[Det[g]]; gi = Map[Factor,Inverse[g],{2}];
vol = FullSimplify[Sqrt[-det], Assumptions->{vp+vm>0,Element[{vp,vm,rr},Reals]}];
zero["det_and_measure",{det+Exp[4 rr] lapse0^2,vol-Exp[2 rr] lapse0}];
zero["inverse",gi.g-IdentityMatrix[2]];
save["metric",g]; save["inverse",gi]; save["sqrt_minus_g",vol];
christ = Table[Together[Sum[gi[[i,m]] (
   D[g[[m,j]],coords[[l]]] + D[g[[m,l]],coords[[j]]] - D[g[[j,l]],coords[[m]]])/2,
   {m,2}]],{i,2},{j,2},{l,2}];
riem = Table[Together[D[christ[[i,l,j]],coords[[q]]] - D[christ[[i,q,j]],coords[[l]]] +
  Sum[christ[[i,q,m]] christ[[m,l,j]] - christ[[i,l,m]] christ[[m,q,j]],{m,2}]],
  {i,2},{j,2},{q,2},{l,2}];
ric = Table[Together[Sum[riem[[i,j,i,l]],{i,2}]],{j,2},{l,2}];
scalar = Factor[Tr[gi.ric]];
zero["Ricci_2d",ric-g scalar/2];
save["Ricci_scalar_original_tx",scalar];
grad[f_] := {D[f,t],D[f,x]};
current[f_] := Together /@ (vol gi.grad[f]);
box[f_] := With[{j=current[f]},(D[j[[1]],t]+D[j[[2]],x])/vol];
ph = phi[t,x];
boxLC = Sum[gi[[i,j]] (D[ph,coords[[i]],coords[[j]]]-
  Sum[christ[[m,i,j]] grad[ph][[m]],{m,2}]),{i,2},{j,2}];
zero["wave_divergence",box[ph]-boxLC];
save["wave",Factor[box[ph]]];
line = FullSimplify[Sqrt[g[[2,2]]],Element[rr,Reals]];
normal = FullSimplify[-gi[[All,1]]/Sqrt[-gi[[1,1]]],
            Assumptions->{vp+vm>0,Element[{vp,vm,rr},Reals]}];
flux[f_] := Together[line normal.grad[f]];
zero["unit_future_normal",{normal.g.normal+1,(g.normal)[[2]],
    normal[[1]] Exp[rr] lapse0-1,line-Exp[rr]}];
zero["flux",flux[ph]-(2 D[ph,t]+(vm-vp) D[ph,x])/(vp+vm)];
save["sqrt_gamma",line]; save["future_normal",normal]; save["weighted_normal_flux",flux[ph]];
noWeyl = {rho -> Function[{tt,xx},0]};
scalar0 = Factor[scalar /. noWeyl];
zShift = D[shift0,x]/lapse0;
compact0 = 2/lapse0 (-D[zShift,t] + D[shift0 zShift,x] - D[lapse0,{x,2}]);
zero["R_rho_zero_compact",scalar0-compact0];
zero["general_Weyl_R",scalar-Exp[-2 rr] scalar0+2 box[rr]];
save["R_rho_zero",scalar0]; save["R_rho_zero_compact",compact0];
static = {v->Function[{tt,xx},speed[xx]], w->Function[{tt,xx},speed[xx]]};
zero["static_symmetric", (scalar0 /. static)+2 speed''[x]/speed[x]];
Print["Levi-Civita tensor and normal done."];

(* 3. Eliminate all positive time derivatives of X^+ and X^- using the
   transport PDE. Each replacement reduces time order by at least one.
   sigma has a first spatial derivative, thus Box sigma needs third jets. *)
xp = plus[t,x]; xm = minus[t,x]; jp = D[xp,x]; jm = D[xm,x];
jetRules = Flatten[Table[{
  Derivative[i,j][plus][t,x] -> D[vp jp,{t,i-1},{x,j}],
  Derivative[i,j][minus][t,x] -> D[-vm jm,{t,i-1},{x,j}]},
  {i,1,2},{j,0,3-i}]];
flow[f_] := f //. jetRules;
sig = rr - Log[jp jm]/2;
jac = flow[{grad[xp],grad[xm]}];
zero["jacobian_volume",Det[jac] Exp[2 sig]/2-vol];
zero["metric_pullback",Transpose[jac].{{0,1},{1,0}}.jac Exp[2 sig]/2-g];
zero["flux_X",flow[{flux[xp]-jp,flux[xm]+jm}]];
zero["chiral_plus",flow[box[fplus[xp]]]];
zero["chiral_minus",flow[box[fminus[xm]]]];
zero["wave_in_labels",flow[box[field[xp,xm]]]-4 Exp[-2 sig] Derivative[1,1][field][xp,xm]];
sigmaWave = Factor[flow[box[sig]]];
sigmaResidual = FullSimplify[Together[scalar+2 sigmaWave]];
zero["R_plus_2_box_sigma",sigmaResidual];
save["R_plus_2_box_sigma",sigmaResidual];
(* Directly check both endpoint orientations at finite regulator. Constants
   in an endpoint drop out. eps lies in the open thermal strip (0,beta). *)
source = -k scalar/2;
Do[
  ch = chiral[sg (xp-pConst),1]+chiral[sg (xm-mConst),-1];
  thermalWave = Together[flow[box[ch]]];
  zero[If[sg==1,"PDE_p1","PDE_p0"],k (thermalWave+sigmaWave)-source],
  {sg,{-1,1}}];
save["box_S",Factor[source]];
Print["Characteristic elimination done."];

(* 4. Stokes on D=J^-(p) intersect {t >= b}, the truncated past cone.
   For J^a=sqrt(-g) g^ab d_b phi and x_L'=w, x_R'=-v, Leibniz gives
   integral div J = -integral_base J^t
      + integral_b^apex [J^x - x_R' J^t]_R + [x_L' J^t - J^x]_L dt .
   Each side becomes minus the total t derivative along that null ray.
   The apex has zero slice length at fixed eps. Orientation matters. *)
{jt,jx} = current[ph];
zero["base_flux",-jt-flux[ph]];
zero["right_null_edge",jx+vp jt+D[ph,t]-vp D[ph,x]];
zero["left_null_edge",vm jt-jx+D[ph,t]+vm D[ph,x]];
(* Fundamental theorem on the two smooth edges. *)
edgePrimitive = -left[t]-right[t];
zero["edge_primitive",D[edgePrimitive,t]+left'[t]+right'[t]];
sides = (edgePrimitive /. t->top)-(edgePrimitive /. t->b);
zero["sides_FTC",sides-(left[b]+right[b]-left[top]-right[top])];
bulkSource = -k intR/2;
single = apexValue /. First[Solve[fluxIntegral+(sides /. {
   left[top]->apexValue,right[top]->apexValue,left[b]->sL,right[b]->sR})
   == bulkSource,apexValue]];
reconstruct = (sL+sR+fluxIntegral)/2;
oneDelta = Factor[single-reconstruct];
zero["single_cap",oneDelta-k intR/4];
save["single_endpoint",single]; save["single_residual",oneDelta];
(* C_i has three components [evaluation at q_i-, evaluation at q_i+,
   integral F_i of sqrt(gamma) n^a d_a], each with weight 1/2.
   In the matrix below row is endpoint 0, column is 1. Both F_i act
   on the other endpoint's base data with fixed independent boundaries.
   D0D1 is the integral over the full Cartesian product of the bases.
   First reconstruct endpoint 0 holding the second variable free.
   Its source depends only on p0, so F1 of that source is zero. Then
   reconstruct 1. Two overlapping caps still contribute additively. *)
pieces = {{sLL,sLR,i1L},{sRL,sRR,i1R},{i0L,i0R,i01}};
weights = {1,1,1}/2; constData = {1,1,0};
zero["Cauchy_constants",weights.constData-1];
innerData = weights.pieces + constData (oneDelta /. intR->rCap0);
both = innerData.weights + (oneDelta /. intR->rCap1);
twoCauchy = (sLL+sLR+sRL+sRR+i1L+i1R+i0L+i0R+i01)/4;
twoDelta = Factor[both-twoCauchy];
zero["double_cap",twoDelta-k (rCap0+rCap1)/4];
save["double_Cauchy",twoCauchy]; save["double_residual",twoDelta];
(* Mixed kernel at t=0+ for X^+(0,x)=X^-(0,x)=x and J=1.
   Derivatives act before restriction. Only the two chiral terms survive.
   J0 J1 factors arise from the two weighted fluxes with the same sign. *)
mixed = D[logDen,{dp,2}]+D[logDen,{dm,2}];
zero["mixed_kernel", -mixed - (Pi/beta)^2 (
  Csch[Pi (dp+I eps)/beta]^2 + Csch[Pi (dm-I eps)/beta]^2)];
save["D0D1_S_at_base_dp_dm_equal_y1_minus_y0",Factor[-k mixed]];
Print["Oriented Stokes and repeated reconstruction done."];

(* 5. Wightman sheet and contact integral.
   For 0<eps<beta/2 the imaginary part of sinh(kBeta(d+i s eps)) has
   sign s. For d<0, Arg = s (Pi-atan[coth(kBeta |d|) tan(kBeta eps)]).
   At d>0 it is s atan[coth(kBeta d) tan(kBeta eps)]. A continuous
   chiral logarithm fixes the sheet even when M winds before n reaches 1. *)
argLimit[sg_,side_] := Limit[
  sg ((1-side) Pi/2 + side ArcTan[ct Tan[eta]]),eta->0,
  Direction->"FromAbove", Assumptions->{ct>1}];
args = Table[argLimit[1,a]+argLimit[-1,d], {a,{1,-1}},{d,{1,-1}}];
zero["thermal_arg_sectors",args-{{0,-Pi},{Pi,0}}];
save["phase_rows_dp_pos_neg_cols_dm_pos_neg",k args];
(* The thermal pole has unit residue. Its regular remainder is analytic
   at zero with real Taylor coefficients. It contributes no imaginary
   mass as eps goes to zero. At fixed base t0 set z=y-x0. Locally
   Delta X^s = A_s z + O(z^2). The correction to the leading pole
   is bounded in a shrinking symmetric interval, since A_s>0. *)
pole = (Pi/beta) Coth[Pi z/beta];
zero["thermal_residue",Limit[z pole,z->0]-1];
dPlus = Together[(2 vv ap + (ww-vv) ap)/(vv+ww)];
dMinus = Together[(-2 ww am + (ww-vv) am)/(vv+ww)];
zero["local_speed_cancellation",{dPlus-ap,dMinus+am}];
local = dPlus/(ap z+I eps) + dMinus/(am z-I eps);
localReal = Together[ComplexExpand[Re[local]]];
localImag = Together[ComplexExpand[Im[local]]];
zero["local_real_odd",localReal+(localReal /. z->-z)];
(* Compute a primitive on the real axis. Differentiate and compare
   directly with the complex pole pair to avoid complex log integration
   constants. The 1/2 Cauchy weight is applied after integration. *)
primitive = -ArcTan[ap z/eps]-ArcTan[am z/eps];
zero["contact_primitive",D[primitive,z]-localImag];
contactAtEps = I k ((primitive /. z->rad)-(primitive /. z->-rad))/2;
contact = Limit[contactAtEps,eps->0,Direction->"FromAbove",
                Assumptions->{ap>0,am>0,rad>0,c>0,n>0}];
zero["contact_future",contact+I Pi k];
zero["contact_vN",Limit[contact,n->1]+I Pi c/6];
(* More generally, endpoints zL,zR have signs sL,sR (non-null).
   Both arctangents tend to sign(z)*Pi/2. *)
coneTerm = -I Pi k (signR-signL)/2;
zero["contact_outside",(coneTerm /. signL->signR)];
zero["contact_inside",(coneTerm /. {signL->-1,signR->1})-contact];
zero["dagger_pole",(local /. eps->-eps)-ComplexExpand[Conjugate[local]]];
save["local_poles",local]; save["contact_half_flux_finite_local",contactAtEps];
save["contact_cone",coneTerm];
(* Conjugation of the thermal field corresponds to eps -> -eps, with
   a real metric, cutoffs and log b. The source is independent of eps:
   the symmetric channel retains it and the antisymmetric one vanishes. *)
zero["real_channel", (source+(source /. eps->-eps))/2 + k scalar/2];
zero["imag_channel",(source-(source /. eps->-eps))/(2 I)];
zero["phase_contact_agreement",contact-I k args[[1,2]]];
Print["Wightman phase and explicit pole integral done."];

(* 6. High-temperature leading limit away from the cone.
   First eps->0+ on the fixed sheet. For z=Pi |d|/beta >0, the
   remainder after z-Log[2] is Log[1-Exp[-2z]]. Subleading log beta
   cannot be replaced by a bounded O(1) at fixed proper cutoffs. *)
zero["sinh_expansion",TrigToExp[Sinh[z]-Exp[z](1-Exp[-2 z])/2]];
zero["asymptotic_sinh",Limit[Log[Sinh[z]]-z+Log[2],z->Infinity]];
zero["thermal_log_subleading",Limit[beta Log[beta],beta->0,Direction->"FromAbove"]];
thermalLeading = kEE Pi/beta (Abs[dy+dt]+Abs[dy-dt]);
zero["spacelike_highT",FullSimplify[thermalLeading-c Pi Abs[dy]/(3 beta),
      Assumptions->{Element[{dy,dt},Reals], Abs[dy]>Abs[dt]}]];
zero["future_highT",FullSimplify[thermalLeading-c Pi dt/(3 beta),
      Assumptions->{Element[{dy,dt},Reals], dt>Abs[dy]}]];
zero["MNZ_3.64_3.65",kEE Pi/beta (dp+dm)-c Pi/(3 beta) ((dp+dm)/2)];
save["highT_vN_eps_to_zero_nonnull",thermalLeading +
   kEE (2 Log[beta/(2 Pi)] - la0-la1 + sig0 + sig1 -
        I Pi thetaFuture + I Pi thetaPast) - lb1];
save["highT_vN_remainder",kEE (Log[1-Exp[-2 Pi Abs[dp]/beta]]+Log[1-Exp[-2 Pi Abs[dm]/beta]])];

(* 7. Geometry benchmarks. Literal I is an independent relabeling of each
   flat null direction. It does not have the requested initial condition
   and its weighted flux coincides with the coordinate time derivative. *)
litP = x+t+Sin[x+t]/4; litM = x-t+Cos[x-t]/5;
vel[p_,m_] := Together /@ {D[p,t]/D[p,x],-D[m,t]/D[m,x]};
harmonic[p_,m_] := 3 Sin[p]/20 - Cos[m]/10;
litV = vel[litP,litM];
litInitial = ({litP,litM} /. t->0) - {x,x};
litRho = harmonic[litP,litM] + Log[D[litP,x] D[litM,x]]/2;
asTxFunction[f_] := Function[Evaluate[f /. {t->Slot[1],x->Slot[2]}]];
fixedMetric[a_,d_,f_] := {v->asTxFunction[a],w->asTxFunction[d],rho->asTxFunction[f]};
litRules = fixedMetric[litV[[1]],litV[[2]],litRho];
zero["literal_I_jets",(grad[rr] /. litRules)-grad[litRho]];
zero["literal_I_speeds",litV-{1,1}];
zero["literal_I_R", scalar /. litRules];
zero["literal_I_flux_defect",(flux[ph] /. litRules)-D[ph,t]];
save["literal_I_velocities",litV]; save["literal_I_initial_offset",litInitial];
(* Supplemental flat control with unequal velocities, no initial relabeling. *)
starP = x + 5 t/4; starM = x - 9 t/10;
starV = vel[starP,starM];
starRules = fixedMetric[starV[[1]],starV[[2]],harmonic[starP,starM]];
zero["supplement_Istar_jets",(grad[rr] /. starRules)-grad[harmonic[starP,starM]]];
zero["supplement_Istar_R",scalar /. starRules];
zero["supplement_Istar_initial",({starP,starM} /. t->0) - {x,x}];
save["Istar_velocities",starV]; save["Istar_flux_minus_dt",Together[(flux[ph] /. starRules)-D[ph,t]]];
dS = fixedMetric[1,1,-Log[1+hh t]];
zero["dS_R",(scalar /. dS)-2 hh^2];
(* Integrate x first at coordinate width 2(top-t), then t. *)
dSIntegrand = 2 (top-t) ((vol scalar) /. dS);
dSPrimitive = 4 (-(1+hh top)/(1+hh t)-Log[1+hh t]);
zero["dS_area_primitive",D[dSPrimitive,t]-dSIntegrand];
dSIntR = (dSPrimitive /. t->top)-(dSPrimitive /. t->b);
ratio = (1+hh top)/(1+hh b);
zero["dS_closed",FullSimplify[dSIntR-4 (ratio-1-Log[ratio]),
     Assumptions->{top>b>=0,hh>0}]];
save["dS_cap_integrated_R",4 (ratio-1-Log[ratio])];
(* A cap of short height ht with apex x0. Freeze speeds at the base point.
   A smooth area weight and O(ht^2) displacement of either ray change the
   first normalized moments only at O(ht^2). Thus R_avg -> R(b,x0).
   If the apex does not approach p0, the fixed first entropy argument
   cannot force localization there. *)
capMoment[f_] := Integrate[Integrate[f,{y,-ww (ht-tau),vv (ht-tau)}],{tau,0,ht}];
centroid = Factor /@ ({capMoment[tau],capMoment[y]}/capMoment[1]);
zero["cap_centroid",centroid-{ht/3,(vv-ww) ht/3}];
save["first_order_centroid_tx_offset",centroid];
save["local_vN_R_coefficient",Limit[oneDelta/intR,n->1]];
zero["local_density",Limit[oneDelta/intR,n->1]-c/24];

report = <|
  "kernel"->$Version, "checks"->checks, "all_passed"->And@@Values[checks],
  "failed_differences"->failures, "expressions"->expressions,
  "assumptions"->{
    "Infinite thermal line, cL=cR=c, normalized TFD and endpoint replica defects, real log b(n) near 1.",
    "Smooth post-quench chart with v+w>0 and both Jacobians positive, w denotes bar v. No shell integral.",
    "Fixed proper cutoffs. Use the continuous chiral logarithms, n to 1 then eps to 0+. Exclude null pairs.",
    "D denotes a past cone truncated by a spacelike base. The two caps count overlap twice."},
  "specification_notes"-><|
    "literal_I"->"The prescribed functions force v=w=1 and X(0,x) differs from x. Omitting the normal factor gives exactly zero extra residual. Istar is a separate normalized control.",
    "MNZ"->"arXiv:2612.12873v1 (3.56-57) split, (3.60) periodic lift, (3.61) separations, (3.62) torus branches, (3.64-65) thermal leading law, (3.66) new coordinates. High T at fixed proper cutoff includes a subleading log beta.",
    "dS"->"With H>0, rho=-log(1+H t) describes a contracting patch with R=+2 H^2.",
    "small_cap"->"For fixed apex x0 as height h shrinks, the centroid is (b+h/3,x0+(v-w)h/3)+O(h^2), not in general the temporal midpoint. At the centroid the linear Taylor term integrates to zero."
  |>
|>;
Export[out,report,"RawJSON"];
Print["Exact checks ",Count[Values[checks],True],"/",Length[checks]," -> ",out];
If[!TrueQ[report["all_passed"]],Exit[1]];
