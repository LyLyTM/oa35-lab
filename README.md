# oa35-lab

Mảng trực giao **OA(3,5,v)** — phòng thí nghiệm số nguyên **exact**,
thư viện chuẩn Python thuần.

> English summary: exact-arithmetic laboratory on orthogonal arrays
> OA(3,5,v) (Zhang--Cao, arXiv:2612.40199, abstract only), whose
> existence is a longstanding open problem especially for v = 2 mod 4.
> Fixing the first three columns to all triples (x,y,z), an OA(3,5,v)
> is a pair of Latin cubes f,g : V^3 -> V such that (f,g) is a bijection
> on every coordinate slice. Bitmask backtracking proves no OA(3,5,2)
> (8 nodes) and no OA(3,5,3) (513 nodes), and finds OA(3,5,4) with no
> backtracking at all (64 nodes). Slicing gives a pair of orthogonal
> Latin squares, so Euler's obstruction is re-proved here: normalised
> orthogonal pairs number 0,1,2,18,0 for v=2..6 (v=6: 1,935,180 MRV
> nodes), hence no OA(3,5,6). Linear forms x,y,z,x+y+z,x+ay+a^2z over
> GF(q) give OA(3,5,q) for every prime power q>=4 (verified q<=13), and
> direct products give v=20,25,35,36. Census at v=4: 13,824 Latin cubes
> with f(0,0,0)=0, of which only 216 (=1/64) have a mate, each with
> exactly 48 mates; 41,472 pairs (f,g) in total. The cube x+y+z over
> Z_4 has no mate at all, while over GF(4) it has 48 and over Z_5 it
> has 720. Linear forms over the ring Z_v exist iff gcd(v,6)=1, with a
> CRT closed form (prime p: (p-1)^3(p-1)(p-2)(p-3)). Partial arrays
> (length-5 distance>=3 codes): maximum 4 at v=2 (proved), 18 found at
> v=3, greedy 115/216 at v=6 and 557/1000 at v=10.

## Nguồn cảm hứng và phạm vi

Bài báo: *A lower bound for the existence of OA(3,5,v)* (Jiwen Zhang,
Haitao Cao, arXiv:2612.40199, nộp 24/12/2026). Lab này **chỉ đọc
abstract**, không đọc toàn văn. Abstract định nghĩa OA(t,k,v) chỉ số
một là mảng `v^t × k` trên `v` ký tự sao cho mọi `t` cột chứa mỗi bộ
`t` có thứ tự đúng một lần; tồn tại OA(3,5,v) là bài toán mở lâu năm,
đặc biệt khi `v ≡ 2 (mod 4)`; bài báo giới thiệu cấu trúc `ITD+`, dựng
đệ quy OA(3,k,v) và cận dưới cho OA(3,5,v) (khẳng định của tác giả).

Lab **không** tái lập `ITD+`, phép dựng đệ quy hay giá trị cận dưới của
tác giả (cần toàn văn). Lab kiểm chứng exact ở `v` nhỏ bằng định nghĩa
trọn abstract: cố định ba cột đầu là mọi bộ ba `(x,y,z)`, hai cột còn
lại là hàm `f,g : V^3 → V`; mười phép chiếu ba cột tương đương với
`f,g` là Latin cube (song ánh theo từng biến) và `(f,g)` song ánh trên
mỗi lát cắt tọa độ. Solver backtracking bitmask, census toàn bộ nghiệm
ở `v=4`, dựng tuyến tính trên trường hữu hạn `GF(q)` tự cài, tích trực
tiếp, đếm dạng tuyến tính trên vành `Z_v`, và mảng một phần (mã độ dài
5 khoảng cách ≥ 3).

## Phát hiện chính (exact, kiểm chứng bằng test/benchmark)

- **Không tồn tại ở `v=2,3,6`, tồn tại từ `v=4`.** Solver chứng minh
  OA(3,5,2) không tồn tại trong 8 nút, OA(3,5,3) trong 513 nút;
  OA(3,5,4) tìm được không cần quay lui (64 nút = 64 ô), OA(3,5,5)
  trong 3.086 nút. Lát cắt `x = const` của OA(3,5,v) là OA(2,4,v) —
  một cặp Latin square trực giao — và census chuẩn hoá (hàng đầu của
  cả hai bảng và cột đầu của bảng thứ nhất cố định) cho số cặp
  `0, 1, 2, 18, 0` tại `v=2..6`; riêng `v=6` là 1.935.180 nút MRV,
  tức vật cản Euler được chứng minh lại tại đây, nên OA(3,5,6) không
  tồn tại. Ablation: OA(3,4,6) vẫn tồn tại (`f=x+y+z`), chỉ cột thứ
  năm là không thêm được.
- **Dựng tuyến tính trên `GF(q)` cho mọi lũy thừa nguyên tố `q ≥ 4`.**
  Năm dạng `x, y, z, x+y+z, x+ay+a²z` với `a ∉ {0,1,-1}`: mọi định thức
  con 3×3 đều là `±1, ±a, ±a², ±(a-1), ±(a²-1), ±(a²-a)` khác 0.
  Kiểm chứng exact `q = 4,5,7,8,9,11,13` (trường `GF(p^n)` tự cài,
  đa thức bất khả quy tự tìm). Tích trực tiếp cho OA(3,5,20),
  OA(3,5,25), OA(3,5,35), OA(3,5,36) — kiểm chứng đủ mười phép chiếu.
  Theo hai phép dựng này cộng chứng minh không tồn tại, trong
  `v=2..36` còn `10,12,14,15,18,21,22,24,26,30,33,34` là lab chưa dựng
  được (không khẳng định chúng mở hay đã biết trong văn liệu).
- **Census `v=4`: chỉ 1/64 Latin cube có bạn ghép.** Latin cube với
  `f(0,0,0)=0`: 1 (v=2), 8 (v=3), 13.824 (v=4). Cặp `(f,g)` chuẩn hoá
  `f(0,0,0)=g(0,0,0)=0` có 2.592, tổng cộng 41.472 cặp. Trong 13.824
  cube chuẩn hoá chỉ 216 cube (= 1/64) ghép được thành OA(3,5,4), và
  **mỗi cube ghép được có đúng 48 mate** — không có cube nào có số
  mate khác. Trung bình trên mọi cube chỉ 0,75 mate.
- **Cùng công thức `x+y+z`, vành giết chết, trường cứu sống.** Cube
  `f=x+y+z` trên `Z_4` không có mate nào (kể cả `g` phi tuyến, census
  520 nút); trên `GF(4)` có đúng 48 mate; trên `Z_5` có 720 mate;
  trên `Z_3` có 0. Cấu trúc cộng của vành/trường quyết định tính ghép
  được, không phải công thức.
- **Dạng tuyến tính trên `Z_v` tồn tại iff `gcd(v,6)=1`.** Đếm exact
  cặp hệ số `(a,b)`: 0 tại mọi `v` chia hết cho 2 hoặc 3 trong
  `v=2..13`; `p=5: 1.536`, `p=7: 25.920`, `p=11: 720.000`,
  `p=13: 2.280.960`. Dạng đóng qua CRT: mod `p^e`, định thức con
  `a_i b_j − a_j b_i` là đơn vị iff ba tỉ số `a_i/b_i` phân biệt mod
  `p`, cần ba phần tử phân biệt của `F_p^*` — bất khả thi khi
  `p ∈ {2,3}`; số đếm là `φ(p^e)³(p−1)(p−2)(p−3)p^{3(e−1)}` cho
  `p ≥ 5`, khớp brute-force `v ≤ 10`. Tuyến tính "gần đúng" nhất khi
  bị cấm: `f=x+y+z` với `g` tuyến tính tốt nhất vẫn thiếu 64 bộ ba
  chiếu tại `v=4`, 288 tại `v=6`, 486 tại `v=9` (chỉ một phép chiếu
  hỏng), 1.000 tại `v=10`.
- **Góc nhìn mã MDS.** Hàng của OA(3,5,q) là mã độ dài 5, `q³` từ mã,
  khoảng cách tối thiểu đúng 3 — chạm cận Singleton. Phân phối khoảng
  cách: `q=5` là `{3: 2500, 4: 2500, 5: 2750}`; `q=4` là
  `{3: 960, 4: 480, 5: 576}`.
- **Mảng một phần.** Bỏ yêu cầu đầy đủ, giữ mười phép chiếu đơn ánh
  (mã khoảng cách ≥ 3): cực đại tại `v=2` là 4/8 (max-clique chứng
  minh), tại `v=3` tìm được 18/27 (chưa chứng minh cực đại trong lab),
  tham lam ngẫu nhiên seed cố định được 115/216 tại `v=6` (cận lát cắt
  ≤ 210 vì mỗi lát ≤ 35) và 557/1000 tại `v=10` — khoảng cách tới
  mảng đầy đủ vẫn lớn ở đúng các `v` khó.

## Chạy

```bash
python3 -m unittest discover -s tests -v   # 23 test
python3 -m benchmarks.bench                # 10 bảng, ~30 giây
```

## Cấu trúc

- `oa35lab/core.py` — kiểm chứng phép chiếu, `GF(p^n)`, dựng tuyến
  tính/tích, solver `(f,g)` bitmask, census Latin cube/cặp, đếm mate,
  cặp Latin trực giao MRV, đếm tuyến tính `Z_v` (brute-force + dạng
  đóng CRT), phân phối khoảng cách, mảng một phần tham lam/max-clique.
- `tests/test_oa35lab.py` — 23 test exact (gồm chứng minh không có cặp
  Latin trực giao cấp 6 và census `v=4`).
- `benchmarks/bench.py` — 10 bảng số liệu ở trên.

## Hướng tiếp theo (v0.2)

- Đọc toàn văn đối chiếu định nghĩa `ITD+`, phép dựng đệ quy OA(3,k,v)
  và giá trị cận dưới của tác giả; thử dựng cho `v ≡ 2 (mod 4)` nhỏ
  nhất lab chưa chạm được (`v=10, 14`) bằng solver có phá đối xứng
  mạnh hơn hoặc tìm kiếm cục bộ giảm xung đột chiếu.
- Phân loại 216 cube ghép được tại `v=4` theo đẳng cấu (isotopy) và
  đối chiếu với cube cộng của `GF(4)`.
- Chứng minh cực đại mảng một phần `v=3` (18?) bằng cận Delsarte/Plotkin
  exact hoặc branch-and-bound phá đối xứng; mảng một phần `v=6` tiến
  gần cận lát cắt 210.
- OA(3,6,v) và OA(4,6,v) census nhỏ; số mate của cube tuyến tính trên
  `GF(q)` theo `q`.

## Giấy phép

MIT — xem `LICENSE`.
