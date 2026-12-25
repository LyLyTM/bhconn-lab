# bhconn-lab

Liên thông hỗn hợp **Beineke–Harary** trong đồ thị có hướng — phòng thí
nghiệm số nguyên **exact**, thư viện chuẩn Python thuần.

> English summary: exact-arithmetic laboratory on Beineke--Harary mixed
> connectivity (Liu--Zhang, arXiv:2612.40711, abstract only). A pair
> (k, l) is a connectivity pair for distinct u, v if deleting k other
> vertices and l remaining arcs separates u from v and neither count
> can be reduced without increasing the other; the authors claim that
> for l >= 1 there are k+l pairwise arc-disjoint u->v paths, k+1 of
> them pairwise internally vertex-disjoint, both bounds simultaneously
> sharp. Writing l_k for the minimum arc cut after optimally deleting
> k internal vertices, connectivity pairs are exactly the
> Pareto-minimal points (k, l_k). Census: all digraphs n=3,4 (every
> ordered pair) and all 8,192 relevant-arc digraphs at n=5 verify the
> claim with 0 violations; the undirected analogue also holds in census
> n=5,6. The frontier is almost always a slope-(-1) staircase:
> k+l = l_0 at 15,680 of 15,776 connectivity pairs at n=5, the only
> exceptions being the drop-2 shapes ((0,2),(1,0)) and ((0,3),(1,1)),
> 48 digraphs each. A layered complete-bipartite construction
> (layers k+l, k+1, k+l) has frontier l_j = k+l-j for j<=k,
> l_{k+1} = 0, arc packing exactly k+l and internal vertex packing
> exactly k+1, so both bounds are tight at (k, l) simultaneously; a
> single bottleneck vertex makes the frontier slope unbounded
> ((0,l),(1,0)) and a 2l+1-vertex branch construction is sharp for
> (0,l). Ablations: the l>=1 hypothesis is essential in the strongest
> sense (at l=0 the conclusion fails in 4,096/4,096 census cases,
> since V equals the vertex cut k exactly), and Pareto-minimality is
> essential (conclusion fails for 83,861/83,909 non-Pareto achievable
> pairs). No connectivity pair at n=5 is hidden from a Lagrangian
> single-vertex-price search, but the layered family hides its middle
> points. Shortest-path-first greedy arc packing is optimal throughout
> the n=5 census yet fails, rarely, on dense random digraphs.

## Nguồn cảm hứng và phạm vi

Bài báo: *Packing paths in digraphs and the Beineke--Harary conjecture*
(Hongxi Liu, Leilei Zhang, arXiv:2612.40711, nộp 24/12/2026). Lab này
**chỉ đọc abstract**, không đọc toàn văn. Abstract định nghĩa cặp liên
thông `(k, l)` cho hai đỉnh phân biệt `u, v`: xóa `k` đỉnh khác và `l`
cạnh còn lại thì tách được `u` khỏi `v`, và không giảm được số nào mà
không tăng số kia; khẳng định của tác giả là với mọi cặp như vậy có
`l ≥ 1` thì tồn tại `k+l` đường `(u,v)` đôi một không chung cạnh,
trong đó `k+1` đường đôi một không chung đỉnh trong, và cả hai cận
đồng thời sắc — chứng minh giả thuyết Beineke–Harary 1967 dạng mạnh
Enomoto–Kaneko (khẳng định của tác giả, lab không tái lập chứng minh).

Lab hình thức hoá định nghĩa trọn abstract cho đồ thị có hướng đơn
(không vòng lặp, không đa cạnh; "cạnh" hiểu là cung). Đặt `l_k` là số
cung tối thiểu phải xóa để tách `u` khỏi `v` sau khi đã xóa tối ưu `k`
đỉnh trong. Cặp `(k,l)` đạt được (achievable) khi và chỉ khi tồn tại
tập đỉnh xóa `X`, `|X|=k`, với `cut(D-X) ≤ l ≤` số cung còn lại trong
`D-X`; do đó các cặp liên thông đúng là các điểm Pareto-tối thiểu
`(k, l_k)` với `l_k < min_{j<k} l_j`. Quy ước đa cạnh/vòng lặp của bài
báo gốc cần toàn văn nên lab không khẳng định gì về chúng. Mọi tính
toán exact: liệt kê tập con cho cut/frontier, liệt kê đường bitmask
cho packing đồng thời, và Dinic max-flow cài độc lập để đối chiếu hai
số Menger.

## Phát hiện chính (exact, kiểm chứng bằng test/benchmark)

- **Khẳng định đúng trong mọi census.** Toàn bộ đồ thị có hướng
  `n=3,4`, mọi cặp có thứ tự `(u,v)` (49.152 cặp tại `n=4`, 52.224 cặp
  liên thông `l≥1`): 0 vi phạm. Census cung liên quan `n=5` (chỉ 13
  cung có thể ảnh hưởng đường/cut `u→v`, 8.192 đồ thị, 11.680 cặp
  `l≥1`): 0 vi phạm. Đồ thị ngẫu nhiên `n=6..9`: 0 vi phạm trên 508
  cặp kiểm. Bản vô hướng (xóa đỉnh/cạnh, đường không chung cạnh/đỉnh
  trong) cũng đúng trong census `n=5` (1.024 đồ thị) và `n=6`
  (32.768 đồ thị, 59.840 cặp).
- **Frontier gần như luôn là cầu thang dốc −1.** Tại `n=5` chỉ có 10
  dạng frontier; 8 dạng là `(0,m),(1,m−1),…` kết thúc ở `(t,0)` hoặc
  cao nguyên `(t,1)` (cung trực tiếp `u→v` sống sót mọi lần xóa đỉnh:
  `l_{n-2} ≥ 1` trong 4.096/4.096 đồ thị có cung trực tiếp). Hai dạng
  ngoại lệ duy nhất là `((0,2),(1,0))` và `((0,3),(1,1))`, mỗi dạng 48
  đồ thị — độ rơi `l_k − l_{k+1}` bằng 2 chỉ xảy ra 96 lần trong
  24.576 bước. Hệ quả: `k+l = l_0` tại 15.680/15.776 cặp liên thông
  (defect `l_0−k−l` bằng 0; 96 ca defect 1), tức cận `k+l` đường không
  chung cạnh gần như luôn chạm đúng số Menger `A = l_0`.
- **Cả hai cận đồng thời sắc: họ layered.** Ba lớp `L1` (`k+l` đỉnh),
  `L2` (`k+1`), `L3` (`k+l`), cung `u→L1`, `L1→L2` và `L2→L3` hai
  phía đầy đủ, `L3→v` (`n = 3k+2l+3`). Frontier đúng
  `l_j = k+l−j` với `j ≤ k` và `l_{k+1} = 0` (xóa trọn `L2`), số đóng
  gói cung `A = k+l`, số đóng gói đỉnh trong `V = k+1`: tại cặp
  `(k,l)` cả hai cận đều chặt và không nâng được phía nào (kiểm
  `k≤2, l≤3` bằng test, gồm cả khẳng định phủ định `k+l+1`/`k+2`).
  Riêng `(0,l)` có ví dụ sắc nhỏ hơn: một đỉnh nút cổ chai `a` với
  nhánh vào `u→a`, `u→b_j→a` và nhánh ra `a→v`, `a→c_j→v` chỉ cần
  `n = 2l+1` đỉnh, `A = l`, `V = 1`.
- **Độ dốc frontier không bị chặn.** Một đỉnh nút cổ chai duy nhất với
  `l` nhánh vào/ra qua đỉnh phụ phân biệt cho frontier `((0,l),(1,0))`:
  xóa một đỉnh làm `l_0 = l` rơi thẳng xuống 0. Ngược lại họ `m` đường
  song song độ dài 2 cho cầu thang hoàn hảo `l_j = m−j`.
- **Hai giả thiết đều chịu lực.** Điều kiện `l ≥ 1` thiết yếu theo
  nghĩa mạnh nhất: tại điểm `(k,0)` kết luận đòi `V ≥ k+1` nhưng
  `V` đúng bằng cut đỉnh tối thiểu `k` (Menger), nên hỏng
  4.096/4.096 ca census `n=5`. Tính Pareto-tối thiểu cũng thiết yếu:
  kết luận hỏng tại 83.861/83.909 cặp đạt được nhưng không Pareto
  (`l≥1`, `l≤6`) trong cùng census — ví dụ tam giác cộng cung trực
  tiếp, cặp đạt được `(0,3)` không cho 3 đường không chung cạnh.
- **Tìm kiếm Lagrangian hụt điểm giữa của họ layered.** Không cặp liên
  thông nào tại `n=5` nằm ngoài bao lồi dưới của frontier
  (0/15.776), tức một giá đỉnh `λ` duy nhất cũng tìm thấy mọi cặp ở
  quy mô này. Nhưng họ layered giấu điểm giữa: `l = [4,3,0,…]` tại
  `(k,l)=(1,3)` có điểm `(1,3)` không tối thiểu hoá `l+λk` với bất kỳ
  `λ ≥ 0` nào, và `(2,2)`/`(2,3)` cũng bị hụt tương tự — thuật toán
  tham số hoá một giá đỉnh không liệt kê đủ cặp liên thông nói chung.
- **Greedy đường ngắn nhất gần như luôn tối ưu, nhưng không luôn.**
  Đóng gói cung tham lam theo đường ngắn trước đạt tối ưu trong toàn
  bộ census `n=5` (0/6.992 đồ thị có đường), nhưng hỏng hiếm trên đồ
  thị ngẫu nhiên dày: 6/8.371 ca tại `n=6..9`, `p=0,35..0,5`, khe
  luôn đúng 1; test giữ một phản ví dụ `n=6` cụ thể (greedy 2, tối
  ưu 3).
- **Frontier bất đối xứng theo chiều.** `frontier(0,1) ≠ frontier(1,0)`
  trong 3.176/4.096 đồ thị `n=4`. Hai số Menger đối chiếu chéo khớp
  tuyệt đối: `A = l_0` và công thức `V` (cut đỉnh khi không có cung
  trực tiếp; `1 + V(D − cung trực tiếp)` khi có) sai 0 lần trong
  census `n=5`, và max-flow khớp liệt kê packing trên đồ thị ngẫu
  nhiên.

## Chạy

```bash
python3 -m unittest discover -s tests   # 19 test
python3 -m benchmarks.bench             # 10 bảng census/family/ablation, ~29 giây
```

## Cấu trúc

- `bhconn/core.py` — frontier/cặp liên thông, liệt kê đường bitmask,
  packing đồng thời, Dinic max-flow, bao lồi Lagrangian, các họ dựng
  (layered, bottleneck, branch-sharp, parallel), bản vô hướng.
- `tests/test_bhconn.py` — 19 test exact.
- `benchmarks/bench.py` — 10 bảng: census đầy đủ `n=3,4`, census cung
  liên quan `n=5`, bản vô hướng `n=5,6`, họ layered, họ nút cổ
  chai/song song, ngẫu nhiên `n=6..9`, ablation, bao lồi Lagrangian,
  greedy, bất đối xứng.

## Giới hạn và hướng tiếp

Chỉ đọc abstract: không tái lập chứng minh của tác giả, không rõ quy
ước đa cạnh/vòng lặp trong toàn văn. Census dừng ở `n=5` (cung liên
quan) và bản vô hướng `n=6`; họ layered mới kiểm `k≤2, l≤3` bằng máy
(công thức frontier chứng minh được bằng đếm, ghi trong docstring).
Hướng tiếp: đọc toàn văn đối chiếu quy ước; census cung liên quan
`n=6` (21 cung, phá đối xứng); ví dụ sắc tối thiểu theo `n` cho từng
`(k,l)`; phân loại dạng frontier theo defect; thuật toán liệt kê mọi
cặp liên thông không qua bao lồi.

## Giấy phép

MIT.
