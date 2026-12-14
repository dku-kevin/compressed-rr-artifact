import Std

set_option maxRecDepth 50000
set_option maxHeartbeats 8000000
namespace Span

def total (n : Nat) (f : Nat → Nat) : Nat :=
  Nat.rec 0 (fun i a => f i + a) n
def maximum (n : Nat) (f : Nat → Nat) : Nat :=
  Nat.rec 0 (fun i a => max (f i) a) n
def ceilDiv (a b : Nat) : Nat := (a + b - 1) / b
def gap (a b : Nat) : Nat := (a - b) + (b - a)
def sq (a : Nat) : Nat := a * a

-- 20 positive terms of 2 atanh(1/3) and a geometric tail estimate.
def logUpper : Nat := 693147180559946
def logScale : Nat := 10^15
def logTerms : Nat :=
  total 20 (fun i => ceilDiv (2 * 10^21) ((2*i+1)*3^(2*i+1))) +
  ceilDiv (18 * 10^21) (8*41*3^41)
theorem logBound : logTerms < logUpper * 10^6 := by decide +kernel

-- The singleton and pair means have common denominator 128*127*247².
def one (i : Nat) := (273*i + 209*(128-i))*127*247
def two (i : Nat) := i*(i-1)*sq 273 + 2*i*(128-i)*273*209 + (128-i)*(127-i)*sq 209
def fact (n : Nat) : Nat := Nat.rec 1 (fun i a => (i+1)*a) n
def A (i : Nat) := fact 128 / (fact i * fact (128-i)) * 19^i * 13^(128-i)

-- The prior is t = c / F. The minimum posterior is qn / qd.
def F : Nat := 1000
structure Model where
  c : Nat
  qn : Nat
  qd : Nat
  quartic : Bool

def D : Nat := F*128*127*sq 247*32^128
def Q (m : Model) (i : Nat) := m.c * two i
def Z (m : Model) (i : Nat) := (F-m.c) * one i + Q m i
def P (m : Model) (i : Nat) := A i * Z m i
def denominatorChecks (m : Model) : Nat := total 129 fun i =>
  if m.qn*Z m i ≤ m.qd*Q m i ∧ Q m i < Z m i then 1 else 0

def posterior (m : Model) : Prop :=
  0 < m.c ∧ m.c < F ∧ 0 < m.qd ∧ m.qd < 2*m.qn ∧
  denominatorChecks m = 129 ∧ m.qn*Z m 0 = m.qd*Q m 0 ∧
  total 129 (P m) = D ∧ F*total 129 (fun i => A i * Q m i) = m.c*D

instance (m : Model) : Decidable (posterior m) := by unfold posterior; infer_instance

-- kappa = 2 + (8/3) a², plus (32/9) a⁴ when requested, a = qn/qd - 1/2.
def kn (m : Model) : Nat :=
  let h := 2*m.qn - m.qd
  18*sq (sq m.qd) + 6*sq h*sq m.qd + (if m.quartic then 2*sq (sq h) else 0)
def kd (m : Model) : Nat := 9*sq (sq m.qd)
def rowNum (m : Model) (i : Nat) := A i * sq (gap (F*Q m i) (m.c*Z m i))
def vSum (m : Model) : Nat := total 129 fun i => ceilDiv (rowNum m i) (Z m i)
def roundedUp (m : Model) : Prop :=
  (total 129 fun i =>
    if rowNum m i ≤ ceilDiv (rowNum m i) (Z m i) * Z m i then 1 else 0) = 129

instance (m : Model) : Decidable (roundedUp m) := by unfold roundedUp; infer_instance

-- Integer test vectors for the span thresholds 0 and 11 in Part J.
def z0 : List Int := [
  -3612305, -3345703, -3196289, -3047852, -2898926, -2757812, -2604004, -2456055,
  -2309814, -2163574, -2016602, -1871338, -1726318, -1581543, -1436035, -1292114,
  -1148071, -1004639, -1000000, -1000000, -1000000, -1000000, -1000000, -1000000,
  -1000000, 1000000, 1000000, 1000000, 1000000, 1000000, 1000000, 1000000,
  1108521, 1246826, 1384277, 1522095, 1659180, 1796021, 1932129, 2068848,
  2204102, 2340088, 2475098, 2610352, 2744629, 2878906, 3013184, 3146973,
  3361328]
def b0 : List Int := [
  -7083435, -6538465, -6232119, -5926983, -5619913, -5327937, -5008341, -4699312,
  -4391939, -4082181, -3767796, -3453079, -3133505, -2806810, -2466665, -2110380,
  -1712046, -1101069, -1000092, -1000061, -1000061, -1000061, -1000061, -1000061,
  -1000061, 999939, 999939, 999939, 999939, 999939, 999939, 999939,
  999939, 999939, 999939, 999939, 999939, 999939, 999939, 999939,
  999939, 999939, 999939, 999939, 999939, 999939, 999939, 999939,
  999939]
def z11 : List Int := [
  -1239746, -1147461, -1097168, -1045687, -1015691, -1045240, -1096040, -1166272,
  -1239039, -1190166, -1076663, -971515, -877643, -798907, -443835, -394427,
  -346033, -299189, -258560, -229230, -200313, -167766, -140094, -118304,
  -103717, 208356, 227399, 253138, 283502, 305890, 340743, 383832,
  429364, 476850, 524091, 571210, 936826, 1022122, 1120653, 1224235,
  1169829, 1106769, 1055064, 1022353, 1005019, 1000000, 1033691, 1079590,
  1153809]
def b11 : List Int := [
  -1193534, -1193534, -1193534, -936664, -837848, -741059, -647370, -566113,
  -507453, -449618, -384524, -329181, -285602, -256427, 48993, 48993,
  48993, 48993, 48993, 48993, 48993, 48993, 48993, 48993,
  48993, 367719, 405805, 457282, 518012, 562787, 632492, 718671,
  809735, 904706, 999188, 999188, 999188, 999451]

def M : Nat := 1000000
def shift : Nat := 8*M
def atIndex (xs : List Int) (j : Nat) : Nat := ((xs.getD j 0) + (shift : Int)).toNat
def projected (i : Nat) := min 48 (i-52)

structure Test where
  d : Nat
  z : List Int
  b : List Int

def single : Test := ⟨0,z0,b0⟩
def short : Test := ⟨11,z11,b11⟩

def alpha (T : Test) (j : Nat) : Nat :=
  let x := atIndex T.z j
  max (sq (gap x shift) - sq M) (maximum (T.d+1) fun r =>
    let s := j-r
    if s + T.d ≤ 48 then sq (gap x (atIndex T.b s)) else 0)

def valid (T : Test) : Prop :=
  T.z.length = 49 ∧ T.b.length + T.d = 49 ∧
  T.z.all (fun x => decide (-8000000 ≤ x)) = true ∧
  T.b.all (fun x => decide (-8000000 ≤ x)) = true ∧
  (total 49 fun j => if sq (gap (atIndex T.z j) shift) ≤ alpha T j + sq M then 1 else 0) = 49 ∧
  (total (49-T.d) fun s => total (T.d+1) fun r =>
    if sq (gap (atIndex T.z (s+r)) (atIndex T.b s)) ≤ alpha T (s+r) then 1 else 0)
    = (49-T.d)*(T.d+1)

instance (T : Test) : Decidable (valid T) := by unfold valid; infer_instance

theorem singleValid : valid single := by decide +kernel
theorem shortValid : valid short := by decide +kernel

-- The centered posterior sums to zero under the report law.
def momentSq (m : Model) (T : Test) : Nat :=
  sq (gap (total 129 fun i => A i * (F*Q m i) * atIndex T.z (projected i))
          (total 129 fun i => P m i * m.c * atIndex T.z (projected i)))
def charge (m : Model) (T : Test) : Nat := total 129 fun i => P m i * alpha T (projected i)

-- Prices u, l in 10^-5 microbits and probabilities r in 10^-5 units.
def E (m : Model) : Nat := F*10^5*M*logScale*kn m
def V (m : Model) (l u : Nat) : Nat :=
  vSum m*E m + (F*u-m.c*l)*logUpper*kd m*sq F*D
def lowerTest (m : Model) (T : Test) (l u r : Nat) : Prop :=
  V m l u * (charge m T + r*D*10^7) < momentSq m T * E m

instance (m : Model) (T : Test) (l u r : Nat) : Decidable (lowerTest m T l u r) :=
  by unfold lowerTest; infer_instance

theorem smaller {a b : Nat} (h : a ≤ b) (k : Nat) : k-b ≤ k-a := by
  induction h with
  | refl => exact Nat.le_refl _
  | step h ih => exact Nat.le_trans (Nat.pred_le _) ih

-- A larger pair lower bound and smaller cost and probability caps preserve rejection.
theorem monotone {m : Model} {T : Test} {l u r l' u' r' : Nat}
    (h : lowerTest m T l u r) (hl : l ≤ l') (hu : u' ≤ u) (hr : r' ≤ r) :
    lowerTest m T l' u' r' := by
  have hs : F*u' - m.c*l' ≤ F*u - m.c*l := by
    exact Nat.le_trans (Nat.sub_le_sub_right (Nat.mul_le_mul_left F hu) _)
      (smaller (Nat.mul_le_mul_left m.c hl) _)
  have hv : V m l' u' ≤ V m l u := by
    exact Nat.add_le_add_left (Nat.mul_le_mul_right D (Nat.mul_le_mul_right (sq F)
      (Nat.mul_le_mul_right (kd m) (Nat.mul_le_mul_right logUpper hs)))) _
  exact Nat.lt_of_le_of_lt (Nat.mul_le_mul hv (Nat.add_le_add_left
    (Nat.mul_le_mul_right (10^7) (Nat.mul_le_mul_right D hr)) _)) h

def mainModel : Model := ⟨602,3311,5898,true⟩
theorem checkPosterior : posterior mainModel := by decide +kernel
theorem checkVariance : roundedUp mainModel := by decide +kernel
theorem prOne : lowerTest mainModel single 799388 943075 54900 := by decide +kernel
theorem prTwelve : lowerTest mainModel short 799388 943075 221 := by decide +kernel
theorem costFloor : lowerTest mainModel short 799388 1009620 0 := by decide +kernel

#print axioms logBound
#print axioms singleValid
#print axioms shortValid
#print axioms smaller
#print axioms monotone
#print axioms checkPosterior
#print axioms checkVariance
#print axioms prOne
#print axioms prTwelve
#print axioms costFloor

end Span
