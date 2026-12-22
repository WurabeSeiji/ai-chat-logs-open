// 「三角形ごと」に正規化した走行を見るタブ（Web 版、2026-12-23）。
//   T'_ijk = Σ_pqr T_ipq T_qjr T_rpk / (a_pq b_qr c_rp)。a, b, c は三角形の 3 辺それぞれの長さ。
// 画面・ボタン・表示のしかたは TriStateAnimationModule と同じで、読むデータだけが違う。
// 同じボタンは、同じ初期値の走行。まだ走行が無いボタンは押せない（null）。
// 2026-12-23：種ありの 2×2×2 のボタン 2 つ（最後の 2 列）を足した。このタブだけにある。
// データは export_triangle_normalization_runs_for_unity_viewer_20261223.py の出力。
public class TriStateTriangleNormalizedModule : TriStateAnimationModule
{
    public override string Id => "tri_state_triangle_normalized";
    public override string Title => "正規化あり（三角形ごと）";
    protected override string NoteTail => "、三角形ごとに正規化";
    protected override string[,] Folders => TriangleFolders;

    private static readonly string[,] TriangleFolders =
    {
        { "n8_noseed_tri", "n8_seed1_tri", "n8_seed2_tri", "n8_noseed2_tri", null, null, null, null, null, null, null, null, null, null, null, null, "n8_seeded2_tri", "n8_packed_seeded2_tri" },
        { "n64_noseed_tri", "n64_tri", "n64_seed2_tri", "n64_noseed2_tri", null, null, null, null, null, null, null, null, null, null, null, null, "n64_seeded2_tri", null },
        { null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null },
    };
}
