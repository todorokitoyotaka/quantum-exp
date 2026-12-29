/-! ループ回路の実験 (quantum-exp) のうち、式で言える部分を Lean 4 で証明する (Mathlib 不要)。`lean Proofs.lean` -/

inductive Op | A | B deriving DecidableEq, Repr
open Op

def ABAB : List Op := [A, B, A, B]
def XY8 : List Op := [A, B, A, B, B, A, B, A]

/-! ## 1. 順番: グレイコードと回文 -/

/-- A = 1 ビット目の反転, B = 2 ビット目の反転 -/
def tog : Op → Bool × Bool → Bool × Bool
  | A, (a, b) => (!a, b)
  | B, (a, b) => (a, !b)

def path (s : Bool × Bool) : List Op → List (Bool × Bool)
  | [] => []
  | o :: w => tog o s :: path (tog o s) w

/-- ABAB は 2 ビットのグレイコードの一周: 01, 11, 10, 00 を 1 ビットずつ変えて通る -/
theorem abab_gray : path (false, false) ABAB =
    [(true, false), (true, true), (false, true), (false, false)] := by decide

/-- XY8 = 一周 + その逆順。したがって回文 -/
theorem xy8_mirror : XY8 = ABAB ++ ABAB.reverse := by decide
theorem xy8_palindrome : XY8.reverse = XY8 := by decide

/-! ## 2. 鏡の回しすぎ: 1 次と 2 次の打ち消し
    誤りの向きを (X 成分, Z 成分) で書く。A の誤りは X 向き、B の誤りは Z 向き。
    符号は、それまでに通った相手の操作の回数の偶奇で決まる。 -/

def sgn (b : Bool) : Int := if b then -1 else 1

/-- 各操作で出る誤りの向き (p = これまでの A, B の回数の偶奇) -/
def errs (p : Bool × Bool) : List Op → List (Int × Int)
  | [] => []
  | A :: w => (sgn p.2, 0) :: errs (tog A p) w
  | B :: w => (0, sgn p.1) :: errs (tog B p) w

def total : List (Int × Int) → Int × Int
  | [] => (0, 0)
  | v :: l => (v.1 + (total l).1, v.2 + (total l).2)

/-- 2 次の項 Σ_{i<j} (x_i z_j − z_i x_j)。Y 向きに残る回転の係数 -/
def second : List (Int × Int) → Int
  | [] => 0
  | v :: l => v.1 * (total l).2 - v.2 * (total l).1 + second l

theorem abab_first : total (errs (false, false) ABAB) = (0, 0) := by decide
theorem abab_second : second (errs (false, false) ABAB) ≠ 0 := by decide
theorem xy8_first : total (errs (false, false) XY8) = (0, 0) := by decide
theorem xy8_second : second (errs (false, false) XY8) = 0 := by decide

theorem total_append (l m : List (Int × Int)) :
    total (l ++ m) = ((total l).1 + (total m).1, (total l).2 + (total m).2) := by
  induction l with
  | nil => simp [total]
  | cons v l ih => simp [total, ih, Int.add_assoc]

theorem second_append (l m : List (Int × Int)) :
    second (l ++ m) = second l + second m + ((total l).1 * (total m).2 - (total l).2 * (total m).1) := by
  induction l with
  | nil => simp [second, total]
  | cons v l ih => simp only [List.cons_append, second, total, total_append, ih]; grind

theorem total_reverse (l : List (Int × Int)) : total l.reverse = total l := by
  induction l with
  | nil => rfl
  | cons v l ih => simp only [List.reverse_cons, total_append, ih, total]; ext <;> simp <;> omega

/-- 逆順にすると 2 次の項は符号が変わる -/
theorem second_reverse (l : List (Int × Int)) : second l.reverse = - second l := by
  induction l with
  | nil => rfl
  | cons v l ih => simp only [List.reverse_cons, second_append, ih, total_reverse, second, total]; grind

/-- XY8 の誤りの列は前後対称 -/
theorem xy8_errs_mirror : (errs (false, false) XY8).reverse = errs (false, false) XY8 := by decide

/-- 一般の定理: 誤りの列が前後対称なら、どんな長さでも 2 次の項は消える -/
theorem palindrome_second (l : List (Int × Int)) (h : l.reverse = l) : second l = 0 := by
  have := second_reverse l; rw [h] at this; omega

/-! ## 3. 逆・双対・ダガー (任意の群) -/

class Grp (G : Type) where
  mul : G → G → G
  one : G
  inv : G → G
  assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  one_mul : ∀ a, mul one a = a
  mul_one : ∀ a, mul a one = a
  mul_inv : ∀ a, mul a (inv a) = one

section
variable {G : Type} [Grp G]
open Grp

def prod : List G → G
  | [] => one
  | a :: w => mul a (prod w)

theorem prod_append (u v : List G) : prod (u ++ v) = mul (prod u) (prod v) := by
  induction u with
  | nil => simp [prod, one_mul]
  | cons a u ih => simp [prod, ih, assoc]

/-- ダガー = 順を逆にし、各操作も逆にする。行って戻れば元どおり -/
theorem dagger_cancels (w : List G) : mul (prod w) (prod (w.reverse.map inv)) = one := by
  induction w with
  | nil => simp [prod, one_mul]
  | cons a w ih =>
    have e : prod ((a :: w).reverse.map inv) = mul (prod (w.reverse.map inv)) (inv a) := by
      simp [prod_append, prod, mul_one]
    rw [e]; show mul (mul a (prod w)) _ = _
    rw [assoc, ← assoc (prod w), ih, one_mul, mul_inv]

/-- 「順の逆転」と「各操作の逆転」は、どちらを先にしても同じ -/
theorem dagger_comm (w : List G) : w.reverse.map inv = (w.map inv).reverse := by simp

/-- XY16 が効く理由: 回文なら、各操作を逆にするだけで全体の逆になる。
    a, b は回しすぎを含む実際の操作でよく、どんなに大きなずれでも成り立つ -/
theorem palindrome_echo (w : List G) (h : w.reverse = w) : mul (prod w) (prod (w.map inv)) = one := by
  have := dagger_cancels w; rwa [h] at this

theorem xy16_exact (a b : G) :
    mul (prod [a, b, a, b, b, a, b, a]) (prod ([a, b, a, b, b, a, b, a].map inv)) = one :=
  palindrome_echo _ (by simp)
end

/-! ## 4. ループの長さ: 切れ目をまたぐ鏡の数 -/

/-- 長さ d のループは、パルス k-d と k を混ぜる。切れ目 c をまたぐ (k-d < c ≤ k) 回数 -/
def crossings (d c : Nat) : Nat → Nat
  | 0 => 0
  | n + 1 => crossings d c n + (if d ≤ n ∧ n - d < c ∧ c ≤ n then 1 else 0)

theorem crossings_eq (d c n : Nat) (hd : d ≤ c) : crossings d c n = min n (c + d) - min n c := by
  induction n with
  | zero => simp [crossings]
  | succ n ih => simp only [crossings, ih]; split <;> omega

/-- 切れ目の両側に d 個以上あれば、ちょうど d 回。だから効くのは長さの合計 -/
theorem crossings_exact (d c n : Nat) (h₁ : d ≤ c) (h₂ : c + d ≤ n) : crossings d c n = d := by
  rw [crossings_eq d c n h₁]; omega

theorem loop_sums : (([[1,2,4,8], [1,2,3,5], [1,2,3,5,8], [1,2,4,8,16]] : List (List Nat)).map
    fun ds => (ds.map fun d => crossings d 32 64).sum) = [15, 11, 19, 31] := by decide

/-! ## 5. ジグザグ -/

def sumTo (f : Nat → Int) : Nat → Int
  | 0 => 0
  | n + 1 => sumTo f n + f n

def δ (i j : Nat) : Int := if i = j then 1 else 0

theorem sum_delta (f : Nat → Int) (i n : Nat) : sumTo (fun j => δ i j * f j) n = if i < n then f i else 0 := by
  induction n with
  | zero => simp [sumTo]
  | succ n ih =>
    have e : sumTo (fun j => δ i j * f j) (n + 1) = sumTo (fun j => δ i j * f j) n + δ i n * f n := rfl
    rw [e, ih]; unfold δ
    by_cases h : i = n
    · subst h; simp
    · by_cases h2 : i < n
      · simp [h, h2, Nat.lt_succ_of_lt h2]
      · have h3 : ¬ i < n + 1 := by omega
        simp [h, h2, h3]

/-- ジグザグ等式 (n 次元): ∩ と ∪ をつないだ折れ線は、まっすぐな線 (恒等行列) に等しい -/
theorem snake (n i k : Nat) (hi : i < n) : sumTo (fun j => δ i j * δ j k) n = δ i k := by
  rw [sum_delta (fun j => δ j k)]; simp [hi]

/-- もつれが不完全 (重み c) なら、1 段で c² 倍に弱まる線になる -/
theorem snake_weighted (c : Nat → Int) (n i k : Nat) (hi : i < n) :
    sumTo (fun j => (c i * δ i j) * (c j * δ j k)) n = c i * c i * δ i k := by
  have e : (fun j => (c i * δ i j) * (c j * δ j k)) = fun j => δ i j * (c i * c j * δ j k) := by
    funext j; grind
  rw [e, sum_delta (fun j => c i * c j * δ j k)]; simp [hi]

/-- 雑音 t が足された片割れが、もつれを失う条件 (a-1)(a+t-1) ≥ a²-1 は、
    入力のもつれの強さ a > 1 によらず t ≥ 2 -/
theorem breaks_iff (a t : Rat) (ha : 1 < a) : a * a - 1 ≤ (a - 1) * (a + t - 1) ↔ 2 ≤ t := by
  have h : (a - 1) * (a + t - 1) - (a * a - 1) = (a - 1) * (t - 2) := by grind
  have p : 0 < a - 1 := by grind
  constructor
  · intro H
    rcases (Rat.le_total : 2 ≤ t ∨ t ≤ 2) with h2 | h2
    · exact h2
    · by_cases h3 : t = 2
      · grind
      · have := Rat.mul_pos p (show 0 < 2 - t by grind)
        grind
  · intro H
    have := Rat.mul_nonneg (Rat.le_of_lt p) (show 0 ≤ t - 2 by grind)
    grind

/-! ## 6. グレイコードの番号付け (8 段階) -/

def gray (n : Nat) : Nat := n ^^^ (n >>> 1)
def bits (n : Nat) : Nat := n % 2 + n / 2 % 2 + n / 4 % 2

/-- 隣の段へずれても 1 ビットしか変わらない -/
theorem gray_neighbor : ∀ j : Fin 8, bits (gray j ^^^ gray ((j + 1) % 8)) = 1 := by decide
/-- ふつうの 2 進では 8 か所の合計が 14、平均 1.75 -/
theorem binary_neighbor : ((List.range 8).map fun j => bits (j ^^^ ((j + 1) % 8))).sum = 14 := by decide
theorem gray_injective : ∀ i j : Fin 8, gray i = gray j → i = j := by decide

/-! ## 7. 訂正 -/

/-- 割合 g で直したあとの分散 -/
def after (P s g : Rat) : Rat := (1 - g) * (1 - g) * P + g * g * s

theorem kalman_identity (P s g : Rat) :
    (P + s) * after P s g - P * s = ((P + s) * g - P) * ((P + s) * g - P) := by
  unfold after; grind

theorem sq_nonneg' (x : Rat) : 0 ≤ x * x := by
  rcases (Rat.le_total : 0 ≤ x ∨ x ≤ 0) with h | h
  · exact Rat.mul_nonneg h h
  · have := Rat.mul_nonneg (show 0 ≤ -x by grind) (show 0 ≤ -x by grind)
    grind

/-- どんな割合 g で直しても、分散は P s / (P + s) を下回れない (両辺に P + s を掛けた形) -/
theorem kalman_bound (P s g : Rat) : P * s ≤ (P + s) * after P s g := by
  have h := kalman_identity P s g
  have := sq_nonneg' ((P + s) * g - P)
  grind

/-- 等号は g (P + s) = P のとき、つまりカルマンの割合だけ -/
theorem kalman_unique (P s g : Rat) : (P + s) * after P s g = P * s ↔ (P + s) * g = P := by
  have h := kalman_identity P s g
  constructor
  · intro H
    have h0 : ((P + s) * g - P) * ((P + s) * g - P) = 0 := by grind
    rcases Rat.mul_eq_zero.1 h0 with h1 | h1 <;> grind
  · intro H; grind

/-- 格子 1 つぶんのずれ (論理誤り) は、余りの測定では何度測っても見えない -/
theorem logical_invisible (e a L : Int) : (e + L + a) % L = (e + a) % L := by
  rw [show e + L + a = e + a + L by omega]; simp

/-! ## 8. 壁で増える出口 (実験 9)
p = 壁の道の確率, q = 壁の道から「増えた出口の組」へ行く確率, s² = p q は壁で消える振幅の大きさの 2 乗。
残りの振幅との重なり c は、コーシー・シュワルツの不等式で |c| ≤ s r, r² ≤ (1-p)(1-q) となる (ここまでは手計算)。増分は -s² - 2c -/

/-- 壁を置いて増える分は、経路の数にも回路にもよらず 1/3 以下 -/
theorem wall_gain (p q s r c : Rat) (hp : 0 ≤ p) (hp1 : p ≤ 1) (hq : 0 ≤ q) (hq1 : q ≤ 1) (hs : 0 ≤ s) (_hr : 0 ≤ r)
    (hpq : s * s = p * q) (hrr : r * r ≤ (1 - p) * (1 - q)) (hc : -c ≤ s * r) : -(s * s) - 2 * c ≤ 1 / 3 := by
  have lt_sq : ∀ x y : Rat, 0 ≤ x → x < y → x * x < y * y := fun x y hx h => by
    have h1 := Rat.mul_nonneg hx (show 0 ≤ y - x by grind)
    have h2 := Rat.mul_pos (show 0 < y by grind) (show 0 < y - x by grind)
    grind
  have h2 : 2 * s ≤ p + q := by
    rcases (Rat.le_total : 2 * s ≤ p + q ∨ p + q ≤ 2 * s) with h | h
    · exact h
    · by_cases e : p + q = 2 * s
      · grind
      · have := lt_sq (p + q) (2 * s) (by grind) (by grind)
        have := sq_nonneg' (p - q)
        grind
  have h3 : r ≤ 1 - s := by
    rcases (Rat.le_total : r ≤ 1 - s ∨ 1 - s ≤ r) with h | h
    · exact h
    · by_cases e : 1 - s = r
      · grind
      · have := lt_sq (1 - s) r (by grind) (by grind)
        grind
  have h4 := Rat.mul_nonneg hs (show 0 ≤ 1 - s - r by grind)
  have h5 := sq_nonneg' (1 - 3 * s)
  grind

/-- p = q = 1/3 で 1/3 にちょうど届く -/
theorem wall_gain_tight : ((1:Rat)/3) * (1/3) = (1/3) * (1/3) ∧ ((2:Rat)/3) * (2/3) ≤ (1 - 1/3) * (1 - 1/3) ∧
    -(((1:Rat)/3) * (1/3)) - 2 * (-((1/3) * (2/3))) = 1/3 := by decide +kernel

/-! ## 9. 位相で意味を織り込む (実験 12)
鏡の回転 R と位相反転 Z は Z R Z = R⁻¹ を満たす (2×2 行列で手計算、数値でも確認)。
要素 (s, a) = Z^s R^a の積は (s, a)(t, b) = (s xor t, ±a + b) になる。この積で鎖をたどる -/

def zr (x y : Bool × Int) : Bool × Int := (x.1 ^^ y.1, (if y.1 then -x.2 else x.2) + y.2)

/-- 1 周 = 回転してから、o なら位相反転。p はそれまでの反転の偶奇 -/
def run : Bool → List Bool → Int
  | _, [] => 0
  | p, o :: w => (if p then -1 else 1) + run (p ^^ o) w

def xorAll : List Bool → Bool
  | [] => false
  | o :: w => o ^^ xorAll w

def chainProd : Bool × Int → List Bool → Bool × Int
  | x, [] => x
  | x, o :: w => chainProd (zr (o, 1) x) w

/-- 1 周ぶんの積は、反転の偶奇で向きが変わる回転を 1 回足すだけ -/
theorem zr_cycle (o p : Bool) (A : Int) : zr (o, 1) (p, A) = (o ^^ p, (if p then -1 else 1) + A) := by
  cases o <;> cases p <;> simp [zr]

/-- 位相反転だけの鎖は、全体で「反転 1 回分 + 回転 S 回分」にまとまる (S は ±1 の和) -/
theorem chain_collapse (w : List Bool) (p : Bool) (A : Int) : chainProd (p, A) w = (p ^^ xorAll w, A + run p w) := by
  induction w generalizing p A with
  | nil => simp [chainProd, xorAll, run]
  | cons o w ih =>
    simp only [chainProd, zr_cycle, ih, xorAll, run]
    cases o <;> cases p <;> simp <;> omega

/-- 差分で書く: k 周目のあとに x_k xor x_{k+1} だけ反転 -/
def diffs : Bool → List Bool → List Bool
  | _, [] => [false]
  | x, y :: w => (x ^^ y) :: diffs y w

def sgnSum (q : Bool) : List Bool → Int
  | [] => 0
  | y :: w => (if q ^^ y then -1 else 1) + sgnSum q w

theorem run_diffs (p x : Bool) (w : List Bool) : run p (diffs x w) = sgnSum (p ^^ x) (x :: w) := by
  induction w generalizing p x with
  | nil => cases p <;> cases x <;> simp [diffs, run, sgnSum]
  | cons y w ih =>
    simp only [diffs, run, ih, sgnSum]
    cases p <;> cases x <;> cases y <;> simp

def cnt : List Bool → Int
  | [] => 0
  | y :: w => (if y then 1 else 0) + cnt w

theorem sgnSum_false (w : List Bool) : sgnSum false w = w.length - 2 * cnt w := by
  induction w with
  | nil => simp [sgnSum, cnt]
  | cons y w ih => cases y <;> simp [sgnSum, cnt, ih] <;> omega

/-- 鍵 c と相手 b を差分で書くと、回転の合計は (ビット数) - 2 × (ハミング距離)。
    先頭には両者共通の 0 を置く。よって「ない」の割合は sin²(π/2N · (N - 2d)) = cos²(π d / N) -/
theorem hamming_angle (z : List Bool) : run false (diffs false z) = (z.length + 1) - 2 * cnt z := by
  rw [run_diffs]; simp [sgnSum, sgnSum_false]; omega

#print axioms palindrome_second
#print axioms xy16_exact
#print axioms crossings_exact
#print axioms snake_weighted
#print axioms breaks_iff
#print axioms kalman_unique
#print axioms wall_gain
#print axioms hamming_angle
