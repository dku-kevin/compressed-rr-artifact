import Std
set_option maxRecDepth 60000
set_option maxHeartbeats 32000000

/-! Exact integer verification of the repeated-address lower bounds in Part B.5 (B2 of bounds/converse/Proof.md).
The values w,P16,T16 also occur in Rows.lean. See check_inputs.py.
The square-root witnesses are checked in the kernel. -/
namespace Repeated

def sq (x : Nat) := x*x
def absDiff (x y : Nat) := (x-y)+(y-x)
def smaller (x y : Nat) := if x ≤ y then x else y
def larger (x y : Nat) := if x ≤ y then y else x
def scale := 10^12
def mesh := 10^16
def e0n := 19*13*127
def e0d := 32*32*128

structure Price where
  w : Nat
  p16 : Nat
  t16 : Nat

structure Band where
  j : Nat
  rad : Nat

def prices : List Price := [
  ⟨0, 0, 0⟩,
  ⟨1, 197700611939, 0⟩,
  ⟨2, 178142917413, 0⟩,
  ⟨3, 171128951483, 184128951483⟩,
  ⟨4, 204793520782, 217793520782⟩,
  ⟨5, 235784949017, 248784949017⟩,
  ⟨6, 260092592592, 273092592592⟩,
  ⟨7, 260092592592, 273092592592⟩,
  ⟨8, 260092592592, 273092592592⟩,
  ⟨9, 260092592592, 273092592592⟩,
  ⟨10, 260092592592, 273092592592⟩,
  ⟨11, 260092592592, 273092592592⟩,
  ⟨12, 260092592592, 273092592592⟩,
  ⟨13, 260092592592, 273092592592⟩,
  ⟨14, 260092592592, 273092592592⟩,
  ⟨15, 260092592592, 273092592592⟩,
  ⟨16, 260092592592, 273092592592⟩,
  ⟨17, 260092592592, 273092592592⟩,
  ⟨18, 260092592592, 273092592592⟩,
  ⟨19, 260092592592, 273092592592⟩,
  ⟨20, 260092592592, 273092592592⟩,
  ⟨21, 260092592592, 273092592592⟩,
  ⟨22, 260092592592, 273092592592⟩,
  ⟨23, 260092592592, 273092592592⟩,
  ⟨24, 260092592592, 273092592592⟩,
  ⟨25, 260092592592, 273092592592⟩,
  ⟨26, 260092592592, 273092592592⟩,
  ⟨27, 260092592592, 273092592592⟩,
  ⟨28, 260092592592, 273092592592⟩,
  ⟨29, 260092592592, 273092592592⟩,
  ⟨30, 255501755981, 268501755981⟩,
  ⟨31, 244192615543, 257192615543⟩,
  ⟨32, 232767476363, 245767476363⟩,
  ⟨33, 221276677927, 234276677927⟩,
  ⟨34, 209767287939, 222767287939⟩,
  ⟨35, 198283334279, 211283334279⟩,
  ⟨36, 186866016284, 199866016284⟩,
  ⟨37, 175553897365, 188553897365⟩,
  ⟨38, 164383080756, 177383080756⟩,
  ⟨39, 153387370009, 166387370009⟩,
  ⟨40, 142598415652, 155598415652⟩,
  ⟨41, 132045849275, 145045849275⟩,
  ⟨42, 121757406191, 134757406191⟩,
  ⟨43, 111759037677, 124759037677⟩,
  ⟨44, 102075013702, 115075013702⟩,
  ⟨45, 92728016956, 105728016956⟩,
  ⟨46, 83739228896, 95308581850⟩,
  ⟨47, 75128408469, 85046076140⟩,
  ⟨48, 66913964088, 75360128360⟩,
  ⟨49, 59113019375, 66253109520⟩,
  ⟨50, 51741473154, 57727094990⟩,
  ⟨51, 44814054088, 49783891530⟩,
  ⟨52, 38344370358, 42425060490⟩,
  ⟨53, 32344954693, 35651937640⟩,
  ⟨54, 26827305058, 29465650090⟩,
  ⟨55, 21801921268, 23867089180⟩,
  ⟨56, 17278337749, 18857037170⟩,
  ⟨57, 13265152651, 14436119830⟩,
  ⟨58, 9770053502, 10604736440⟩,
  ⟨59, 6795158272, 7363131580⟩,
  ⟨60, 4352127586, 4711399880⟩,
  ⟨61, 2449555336, 2649489350⟩,
  ⟨62, 1089209115, 1177203470⟩,
  ⟨63, 272397318, 294201900⟩,
  ⟨64, 0, 0⟩,
  ⟨65, 272485104, 293965410⟩,
  ⟨66, 1089919626, 1175308190⟩,
  ⟨67, 2451984188, 2643077700⟩,
  ⟨68, 4357970044, 4696157180⟩,
  ⟨69, 6806778147, 7333255440⟩,
  ⟨70, 9796848075, 10552896890⟩,
  ⟨71, 13326251083, 14353409730⟩,
  ⟨72, 17392617307, 18732912180⟩,
  ⟨73, 21993142612, 23689296400⟩,
  ⟨74, 27124561762, 29220209930⟩,
  ⟨75, 32783133051, 35323034400⟩,
  ⟨76, 38964367387, 41994860910⟩,
  ⟨77, 45663478755, 49232426120⟩,
  ⟨78, 52874778665, 57032170610⟩,
  ⟨79, 60591984294, 65390123700⟩,
  ⟨80, 68773062103, 74301883410⟩,
  ⟨81, 77358655384, 83762567340⟩,
  ⟨82, 86386986161, 93766756100⟩,
  ⟨83, 95842341385, 103896662070⟩,
  ⟨84, 105707637216, 114466875290⟩,
  ⟨85, 115964341062, 125503278560⟩,
  ⟨86, 126592385758, 136996223810⟩,
  ⟨87, 137570075147, 148935159340⟩,
  ⟨88, 148873980230, 161308530980⟩,
  ⟨89, 160478824947, 173478824947⟩,
  ⟨90, 172357360532, 185357360532⟩,
  ⟨91, 184480227269, 197480227269⟩,
  ⟨92, 196815802301, 209815802301⟩,
  ⟨93, 209330032001, 222330032001⟩,
  ⟨94, 221986247206, 234986247206⟩,
  ⟨95, 234744959410, 247744959410⟩,
  ⟨96, 247563635750, 260563635750⟩,
  ⟨97, 260092592592, 273092592592⟩,
  ⟨98, 260092592592, 273092592592⟩,
  ⟨99, 260092592592, 273092592592⟩,
  ⟨100, 260092592592, 273092592592⟩,
  ⟨101, 260092592592, 273092592592⟩,
  ⟨102, 260092592592, 273092592592⟩,
  ⟨103, 260092592592, 273092592592⟩,
  ⟨104, 260092592592, 273092592592⟩,
  ⟨105, 260092592592, 273092592592⟩,
  ⟨106, 260092592592, 273092592592⟩,
  ⟨107, 260092592592, 273092592592⟩,
  ⟨108, 260092592592, 273092592592⟩,
  ⟨109, 260092592592, 273092592592⟩,
  ⟨110, 260092592592, 273092592592⟩,
  ⟨111, 260092592592, 273092592592⟩,
  ⟨112, 260092592592, 273092592592⟩,
  ⟨113, 260092592592, 273092592592⟩,
  ⟨114, 260092592592, 273092592592⟩,
  ⟨115, 260092592592, 273092592592⟩,
  ⟨116, 260092592592, 273092592592⟩,
  ⟨117, 260092592592, 273092592592⟩,
  ⟨118, 260092592592, 273092592592⟩,
  ⟨119, 260092592592, 273092592592⟩,
  ⟨120, 260092592592, 273092592592⟩,
  ⟨121, 260092592592, 273092592592⟩,
  ⟨122, 260092592592, 273092592592⟩,
  ⟨123, 260092592592, 273092592592⟩,
  ⟨124, 260092592592, 273092592592⟩,
  ⟨125, 245873081559, 258873081559⟩,
  ⟨126, 260092592592, 222861177610⟩,
  ⟨127, 192317127576, 168717925750⟩,
  ⟨128, 0, 0⟩
]

def bands : List Band := [
  ⟨212, 389871773793⟩,
  ⟨214, 379473319221⟩,
  ⟨216, 368781778292⟩,
  ⟨218, 357770876400⟩,
  ⟨220, 346410161514⟩,
  ⟨222, 334664010614⟩,
  ⟨224, 322490309932⟩,
  ⟨226, 309838667697⟩,
  ⟨228, 296647939484⟩,
  ⟨230, 282842712475⟩,
  ⟨232, 268328157300⟩,
  ⟨234, 252982212814⟩,
  ⟨236, 236643191324⟩,
  ⟨238, 219089023003⟩,
  ⟨240, 200000000001⟩,
  ⟨242, 178885438200⟩,
  ⟨244, 154919333849⟩,
  ⟨246, 126491106407⟩,
  ⟨248, 89442719100⟩
]

-- L=418/494, H=546/494, g=128/494. The bandwidth is 2/1000.
-- pi_* = (p² - right - (.24/(H+L))²) * 16/3.
def piBase := 19*19*1000*sq (100*964)
def piLoss (j : Nat) :=
  32*32*((j+2)*sq (100*964) + 1000*sq (24*494))
def piN (j : Nat) := 16*(piBase-piLoss j)
def piD := 3*32*32*1000*sq (100*964)

structure Endpoints where
  ln : Nat
  ld : Nat
  un : Nat
  ud : Nat

-- Lower and upper limits for 494² W. The two lower candidates
-- are positive, so we can compare before squaring.
def endpoints (b : Band) : Endpoints :=
  let a := 482*scale - 64*b.rad
  let d := 418*piD + 128*piN b.j
  let upper := 1000*sq (482*scale + 64*b.rad) + 4096*(1000-4*b.j)*sq scale
  if a*piD ≤ d*scale then
    ⟨sq d, sq piD, upper, 1000*sq scale⟩
  else
    ⟨sq a, sq scale, upper, 1000*sq scale⟩

def checkBand (b : Band) : Bool :=
  let target := (1000-4*b.j)*sq scale
  let e := endpoints b
  decide (212 ≤ b.j ∧ b.j+2 ≤ 250 ∧ 0 < b.rad ∧ b.rad < scale ∧
    1000 * sq (b.rad-1) ≤ target ∧ target < 1000 * sq b.rad ∧
    piLoss b.j < piBase ∧ 0 < piN b.j ∧ 0 < e.ln ∧
    0 < e.ld ∧ 0 < e.ud ∧ e.ln*e.ud ≤ e.un*e.ld)

-- I/128² is the row variance, M/494 the row mean, s/64 the absolute sign.
-- mass = mn/md, rep = rn/rd, chi = (cp-cn)/cd.
structure Row where
  variance : Nat
  mean : Nat
  sign : Nat
  mn : Nat
  md : Nat
  rn : Nat
  rd : Nat
  cp : Nat
  cn : Nat

def cd := 63 * 64 * 64 * 494
def row (w : Nat) : Row :=
  let I := w*(128-w)
  let M := 418+w
  let s := absDiff 64 w
  let md := 124*250*I
  let mn := smaller md ((124+250)*128*128)
  let an := smaller (sq s*1000*mn*M) (s*64*15*md*494)
  let ad := 64*64*1000*mn*M
  let cp := 122*12*M*(w-64)
  let cn := 122*(sq s*494 + 12*M*(64-w))
  ⟨I,M,s,mn,md,21*an,4*ad,cp,cn⟩

-- The positive mass and the two bounds on the amplitude are checked
-- independently by multiplication. T16 also respects the diagonal cap.
def checkPrice (p : Price) : Bool :=
  let r := row p.w
  decide (p.w ≤ 128 ∧ p.t16 ≤ p.p16 + 13*10^9 ∧
    (p.t16 = 0 ∨
      (0 < p.w ∧ p.w < 128 ∧ 0 < r.variance ∧ 0 < r.mean ∧
       0 < r.mn ∧ r.mn ≤ r.md ∧ 0 < r.rd ∧
       r.mn * 124 * 250 * r.variance ≤ (124+250)*128*128*r.md ∧
       (r.mn = r.md ∨ r.mn * 124 * 250 * r.variance = (124+250)*128*128*r.md) ∧
       4*r.rn*64*64 ≤ 21*sq r.sign*r.rd ∧
       4*r.rn*64*1000*r.mn*r.mean ≤ 21*r.sign*15*r.md*494*r.rd)))

-- B_- = l/d and B_+ = h/d, with the same positive denominator.
-- C is a common denominator of z0, firstlo, firsthi and second.
def checkCell (r : Row) (t16 : Nat) (b : Band) : Bool :=
  let e := endpoints b
  let il := 31*r.variance*1000*e.ln
  let dl := il + (b.j+2)*sq r.mean*128*128*e.ld
  let ih := 31*r.variance*1000*e.un
  let dh := ih + b.j*sq r.mean*128*128*e.ud
  let d := dl*dh
  let l := il*dh
  let h := ih*dl
  let C := 64*64*cd*r.rd*sq d
  let A := sq r.sign*cd*r.rd
  let R := r.rn*cd*64*64
  let xp := r.cp*r.rd*64*64*d
  let xn := r.cn*r.rd*64*64*d
  let lo := if xn ≤ xp then l else h
  let hi := if xn ≤ xp then h else l
  let z := 2*A*sq l + R*smaller (l*(d-l)) (h*(d-h))
  let fl := absDiff (4*A*sq l + xp*lo + R*(d-h)*(d+2*l)) (xn*lo)
  let fh := absDiff (4*A*sq h + xp*hi + R*(d-l)*(d+2*h)) (xn*hi)
  let neg := xn*lo - (2*A*sq l + xp*lo + R*(d-h)*(d+l))
  -- eps = en / (ed * md * C), since eta * scale = 171/400.
  let ed := 400*sq (1000*e0n)
  let en := 171*sq (b.j*e0d)*r.md*C - ed*r.mn*neg
  -- T16/mesh ≤ lambda₀² [z/C - mn*max(fl,fh)²*ed/(4*en*C)].
  let gain := 4*en*z
  let loss := r.mn*sq (larger fl fh)*ed
  decide (0 < l ∧ l ≤ h ∧ h < d ∧ 0 < C ∧ 0 < en ∧
    t16*sq (31*e0d)*4*en*C + mesh*sq e0n*loss ≤ mesh*sq e0n*gain)

def checkRow (p : Price) : Bool :=
  if p.t16 = 0 then true else bands.all (checkCell (row p.w) p.t16)

theorem priceIndex : prices.map Price.w = List.range 129 := by decide +kernel
theorem bandIndex : bands.map Band.j = (List.range 19).map (fun j => 212+2*j) := by decide +kernel
theorem zeroRows : (prices.filter (fun r => r.t16 == 0)).map Price.w = [0,1,2,64,128] := by decide +kernel
theorem rootsAndBounds : bands.all checkBand = true := by decide +kernel
theorem massesAndCaps : prices.all checkPrice = true := by decide +kernel
theorem repeatedBounds : prices.all checkRow = true := by decide +kernel

#print axioms priceIndex
#print axioms bandIndex
#print axioms zeroRows
#print axioms rootsAndBounds
#print axioms massesAndCaps
#print axioms repeatedBounds
end Repeated
