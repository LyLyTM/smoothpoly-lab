# smoothpoly-lab

Mô hình exact quy mô nhỏ (thư viện chuẩn thuần, số nguyên và
`Fraction` exact) của **đa diện lưới 3 chiều trơn (smooth lattice
3-polytope)**: tại mỗi đỉnh có đúng 3 cạnh gặp nhau và 3 vector cạnh
nguyên thuỷ tạo thành một cơ sở nguyên (định thức ±1). Lab tính exact:
mặt (facet) với pháp tuyến nguyên nguyên thuỷ, đỉnh, cạnh, tính trơn
tại từng đỉnh, điểm lưới, đa thức Ehrhart (đếm điểm lưới trong các
phép giãn rồi nội suy exact, kiểm chứng tại `t = 4`), vector `h*`,
thể tích chuẩn hoá, codegree, và một thuật toán chia nhỏ stellar
(kiểu pulling) để tìm triangulation unimodular.

Cảm hứng từ abstract arXiv:2612.37894 — *Smooth 3-polytopes*
(Christian Haase, Kyle Huang, nộp 22/12/2026): phân loại toàn bộ
12.589 smooth 3-polytopes có tối đa 50 điểm lưới; tất cả thỏa phỏng
đoán Oda, hơn nữa đều có regular unimodular triangulation; đưa ra
smooth polytope nhỏ nhất có hệ số Ehrhart âm; và một chứng minh tổ
hợp mới rằng smooth 3-polytope phải có mặt tam giác hoặc tứ giác.
Lab này **chỉ đọc abstract**, không tái lập thuật toán phân loại hay
các chứng minh. Cơ chế được hình thức hoá exact ở quy mô nhỏ và kiểm
chứng trên census exhaustive cùng các họ tham số.

## Chạy

```bash
python3 -m unittest discover -s tests   # 18 test, ~1 giây
python3 benchmarks/benchmark.py         # 10 bảng exact, ~53 giây
```

## Phát hiện chính (mô hình tự đặt, exact)

- **Census nhỏ chỉ có ba kiểu tổ hợp trơn**: mọi tập con của
  `{0,1}^3` (151 đa diện đầy chiều, 69 trơn) và của lưới `3×2×2`
  (3.646 đầy chiều, 598 trơn) cho đa diện trơn chỉ thuộc ba kiểu mặt:
  tứ diện `(3,3,3,3)`, lăng trụ tam giác `(3,3,4,4,4)` và khối hộp
  `(4,4,4,4,4,4)`. Mọi mặt của chúng đều là tam giác/tứ giác, khớp
  với câu trong abstract ở quy mô này.
- **Nhưng mặt bát giác vẫn trơn theo định nghĩa đỉnh–định thức**:
  lăng trụ trên bát giác Delzant (hình vuông `[0,3]^2` cắt 4 góc)
  có 24 điểm lưới, hai mặt bát giác, tám mặt tứ giác, và định thức
  tại mọi đỉnh đều bằng ±1 — tức là trơn theo tiêu chuẩn chuẩn.
  Census cắt góc khối `[0,3]^3` (độ sâu 0..2 ở 8 góc, 6.551 đa diện,
  617 trơn) cũng cho đa diện trơn có mặt lớn nhất là ngũ giác (44),
  lục giác (300), thất giác (148), bát giác (63). Vậy câu "mặt tam
  giác hoặc tứ giác" trong abstract phải đi kèm một điều kiện hoặc
  định nghĩa mà abstract không nêu (lab chỉ đọc abstract nên không
  kết luận xa hơn); ở đây nó được ghi nhận như một điểm cần đối chiếu
  với toàn văn, không phải một phản bác.
- **Không tìm thấy hệ số Ehrhart âm nào**, dù abstract nói ví dụ trơn
  nhỏ nhất tồn tại trong phân loại ≤50 điểm: 0/355 họ tham số
  (hộp `a×b×c`, Cayley ba đoạn, Lawrence xoắn, lăng trụ bát giác),
  0/617 đa diện trơn cắt góc `[0,3]^3`, 0/152 đa diện trơn cắt góc
  ngẫu nhiên có seed từ `[0,n]^3` với `n = 4..6` (tối đa 338 điểm
  lưới), 0/75 Lawrence co giãn trơn. Ví dụ âm nhỏ nhất phải xoắn hơn
  hẳn các họ cắt góc/lăng trụ này.
- **Nhiều họ luôn trơn**: mọi hộp `a×b×c` (125/125), mọi lăng trụ
  Lawrence xoắn `(p,q)` (81/81), mọi Cayley ba đoạn (125/125) đều
  trơn; đơn hình `conv{0, e1, e2, (a,b,c)}` trơn **khi và chỉ khi
  `c = 1`** (49/196 trong census `a,b ∈ [-3,3]`, `c ∈ [1,4]`).
  Lawrence co giãn chỉ trơn 75/225.
- **Tứ diện Reeve là vật cản sạch**: `conv{(0,0,0),(1,0,0),(0,1,0),
  (1,1,r)}` rỗng (4 điểm lưới) với thể tích chuẩn hoá `r`,
  `h* = (1, 0, r-1, 0)`, không trơn khi `r > 1`, và thuật toán
  stellar không chia nhỏ được nó (mảnh thể tích `r` còn nguyên).
- **Stellar tham lam kẹt ngay cả trên đa diện trơn**: fan từ một đỉnh
  rồi chia nhỏ tại điểm lưới chỉ đạt triangulation unimodular ở
  570/598 đa diện trơn trong census `3×2×2` (28 trường hợp kẹt với
  mảnh rỗng thể tích 2); với lăng trụ bát giác, 0/80 lần thử (mọi
  đỉnh làm apex × 5 thứ tự điểm có seed) đạt unimodular, mảnh lớn
  nhất tốt nhất vẫn thể tích 2 trong khi thể tích toàn phần là 42.
  Triangulation unimodular đều (regular) mà abstract khẳng định tồn
  tại không đến từ thuật toán tham lam này; tính regular không được
  kiểm chứng ở đây.
- **Số học Ehrhart khớp exact trên toàn census**: đối ngẫu Ehrhart
  `L(-1) = -#(điểm trong)` và `sum(h*) = thể tích chuẩn hoá` đúng
  trên cả 3.646 đa diện của census `3×2×2`, 0 vi phạm. Trên 598 đa
  diện trơn: codegree 2/3/4 tương ứng hộp/lăng trụ/tứ diện
  (54/296/248), thể tích chuẩn hoá không bao giờ vượt số điểm lưới
  (hiệu trong `[-3, 0]`, bằng nhau 16/598), và không đa diện trơn
  nào trong census có `h*` đối xứng (palindromic) — trong khi
  cross-polytope không trơn có `h* = (1,3,3,1)`.

## Cấu trúc

- `smoothpoly/model.py` — hull exact (mặt từ mọi bộ ba điểm), tính
  trơn, Ehrhart/`h*`/codegree, chia nhỏ stellar, các họ tham số,
  census tập con.
- `benchmarks/benchmark.py` — 10 bảng exact tái lập mọi số trên.
- `tests/test_model.py` — 18 test.

## English summary

Exact small-scale lab for smooth lattice 3-polytopes (stdlib only,
integer/`Fraction` arithmetic), inspired by the abstract of
arXiv:2612.37894 (Haase–Huang), which classifies all 12,589 smooth
3-polytopes with at most 50 lattice points. Exhaustive censuses of
subsets of `{0,1}^3` and a `3x2x2` grid find only tetrahedra,
triangular prisms and boxes among smooth polytopes; yet a prism over
a Delzant octagon (24 lattice points) and 617 smooth corner-truncated
cubes have pentagonal-to-octagonal facets while satisfying the
vertex-determinant smoothness criterion, so the abstract's
triangular/quadrilateral-face statement must carry a qualifier the
abstract does not state. No negative Ehrhart coefficient was found in
any family or census tried (including smooth truncations with up to
338 lattice points). Boxes, twisted Lawrence prisms and Cayley
polytopes of three segments are always smooth; a simplex
`conv{0,e1,e2,(a,b,c)}` is smooth iff `c = 1`. Greedy stellar
subdivision reaches a unimodular triangulation for only 570/598
smooth census polytopes and 0/80 tries on the octagon prism, so the
regular unimodular triangulations of the abstract need more than the
greedy algorithm.
