// 三角形ループ積の状態 T_ijk（N x N x N の実数の配列）を 3D で見るタブ（Web 版、2026-12-12）。
// Mac 版（次元の生成構造/.../unity_tri_state_viewer_20261212）と同じ表示を、公開用のタブとして作り直したもの。
//   - N = 8 / 64 / 512 と、種の入れ方（種なし / 種 1 / 種 2）を選ぶ（初期は N = 64 の種 1）。
//     2026-12-14：種の入れ方の切替を足した。N = 512 は種 2 だけ（12/17 に種なし 2 を足した）。走行の無い組み合わせのボタンは押せない。
//       種なし = 表だけ。種 1 = 種を (0,1,0) の 1 か所に 1/10000。種 2 = 8×8×8 の区画ごとに種 (0,1,0) を 1/640000。
//     2026-12-16：全てのマスに毎歩種を足す走行（12/15、エンジン v0_4）を足した。2 段目のボタンで選ぶ。
//       ＋ε = 毎歩 ε を足す。交互 = ＋ε と −ε を 1 歩ごとに入れ替える。A / B / C は ε = 1/10000 / 1/640000 / 1/40960000。
//       N = 8 は 6 通り（40,000 歩まで）、N = 64 は A の 2 通り（400 歩まで）。表示するのは、その歩の種を足す前の状態。
//     2026-12-17：「種なし 2」を足した（1 段目の 4 つ目のボタン）。積表ではなく、2×2×2 の安定な周期 2 の符号配列
//       (+1 +1 +1 -1 -1 -1 +1 -1) を、全ての 8×8×8 区画の同じ 8 マス（i,k ∈ {6,7}、j ∈ {0,1}）に置いた状態から、種なしで走らせたもの。
//       N = 8・64 は 40,000 歩まで、N = 512 は 100 歩まで。
//     τ のスライダーは、状態が保存されている歩にだけ止まる。
//   - Auto は初期が ON。一定の間隔で次の歩へ進む。スライダーを動かすと止まる。
//   - 値のあるマス (i,j,k) に球を置く。赤がプラス、緑がマイナス。
//   - 下の帯は、その歩の値の大きさの分布（横軸 d = その歩の最大から何ビット下か）。
//     カットオフより小さいマスは 3D に出さない。球の半径 = 基準 x サイズ% x (1 - d / カットオフ)。
//   - 球の基準の半径はマスの間隔の半分（N = 8, 64, 512 で 1 : 1/8 : 1/64）。
// データは StreamingAssets/tri_states（変換スクリプト export_states_for_unity_viewer_20261212.py の
// --max-d 2048 --gzip の出力）。歩ごとに必要になったときに HTTP で読む。
using System;
using System.Collections;
using System.Collections.Generic;
using System.IO;
using System.IO.Compression;
using System.Runtime.InteropServices;
using TMPro;
using Unity.Collections;
using UnityEngine;
using UnityEngine.Networking;
using UnityEngine.Rendering;
using UnityEngine.Rendering.Universal;
using UnityEngine.UI;

public class TriStateAnimationModule : MonoBehaviour, IAnimationModule
{
    // 2026-12-23：画面とボタンを変えずに、データだけを替えたタブ（TriStateTriangleNormalizedModule）を作れるように、
    //   名前・データの表・説明の末尾の 3 つを継承先で差し替えられるようにした。
    public virtual string Id => "tri_state";
    public virtual string Title => "三角形ループ積の状態";
    protected virtual string[,] Folders => PureTriFolders;
    protected virtual string NoteTail => "";

    [Serializable] public class FrameInfo { public int tau; public string file; public int count; public int count_total; public float dmax; public string source_sha256; }
    [Serializable] public class IndexInfo { public int N; public string desc; public string source_states; public float dmax; public FrameInfo[] frames; }

    private const float AxisMaxBits = 2048f;   // 帯の右端
    private const int Bins = 256;
    private const float AutoInterval = 0.6f;
    private const float DockHeight = 334f;   // 2026-12-18：4 段目（基点＋ε）のぶんさらに 38 増やした。 2026-12-18：3 段目（基準からの変位）のぶん 38 増やした
    private const float RowShift = 152f;     // 2026-12-18：3・4 段目のぶん 38 ずつ増やした。 2026-12-14：1 段目に N と種の選択を置いた。2026-12-16：2 段目に毎歩の種の選択を置いた。それより下の段をこの分だけ下げる
    private static readonly int[] Sizes = { 8, 64, 512 };
    private const int FirstRowSeeds = 4;     // SeedNames の先頭 4 つは 1 段目、残り（毎歩の種）は 2 段目に置く
    private const int FirstDisp = 10;        // 2026-12-18：SeedNames の 10 番から先は「基準からの変位」（3 段目。N = 8 と、2026-12-19 から N = 64。ボタンは (1)(2)(3) で兼用）
    private const int FirstBase = 13;        // 2026-12-18：SeedNames の 13 番から先は「基点＋ε」（4 段目、N = 64 だけ）
    private const int FirstSeeded = 16;      // 2026-12-23：SeedNames の 16 番から先は「種ありの 2×2×2」（3・4 段目の右側）。データの表にこの列があるタブにだけボタンを出す
    private const int NoSeed2 = 3;           // 「種なし 2」の添字（2026-12-17）。初期値が積表ではないので、説明の行を別に作る
    private static readonly string[] SeedNames = { "種なし", "種 1", "種 2", "種なし 2", "＋ε A", "＋ε B", "＋ε C", "交互 A", "交互 B", "交互 C", "(1)", "(2)", "(3)", "(1)", "(2)", "(3)", "2×2×2 種あり（スカスカ）", "2×2×2 種あり（ギチギチ）" };
    // データの置き場所（StreamingAssets/tri_states の下のフォルダ）。[N の添字, 種の添字]。null は走行なし。
    // n8_packed_displacement_1〜3（2026-12-18）は状態そのものではなく基準の走行からの変位で、別の読出しスクリプトが書く
    //   （論文フォルダの readout_n8_packed_8x8x8_cell_000_times_1_plus_eps_displacement_..._20261218.py）。
    // n64_packed_displacement_1〜3（2026-12-19）は 64×64×64 のギチギチの同じ読出し（readout_n64_packed_64x64x64_..._20261218.py）。
    //   写すのは tools/copy_displacement_frames_of_packed_n8_and_n64_runs_into_unity_streaming_assets_20261219.py。
    // n64 と n512 は 12/12 のフォルダ名のまま（変換スクリプト export_states_for_unity_viewer_20261212.py の表と同じ）。
    private static readonly string[,] PureTriFolders =
    {
        { "n8_noseed", "n8_seed1", "n8_seed2", "n8_noseed2", "n8_every_plus_a", "n8_every_plus_b", "n8_every_plus_c", "n8_every_alt_a", "n8_every_alt_b", "n8_every_alt_c", "n8_packed_displacement_1", "n8_packed_displacement_2", "n8_packed_displacement_3", null, null, null },
        { "n64_noseed", "n64", "n64_seed2", "n64_noseed2", "n64_every_plus_a", null, null, "n64_every_alt_a", null, null, "n64_packed_displacement_1", "n64_packed_displacement_2", "n64_packed_displacement_3", "n64_base_eps_1", "n64_base_eps_2", "n64_base_eps_3" },
        { null, null, "n512", "n512_noseed2", null, null, null, null, null, null, null, null, null, null, null, null },
    };
    private static readonly string[] TableNames = { "O8 の表", "O8xO8 の表", "O8xO8xO8 の表" };
    private static readonly string[] SeedNotes =
    {
        "種なし（表だけ）",
        "種 1：種を (0,1,0) の 1 か所に 1/10000",
        "種 2：8×8×8 の区画ごとに種 (0,1,0) を 1/640000",
        "種なし 2：2×2×2 の安定な周期 2 の符号配列を、全ての 8×8×8 区画の同じ 8 マスに置いた状態から、種なし",
        "毎歩の種 ＋ε A：全てのマスに毎歩 1/10000 を足す（表示は、その歩の種を足す前の状態）",
        "毎歩の種 ＋ε B：全てのマスに毎歩 1/640000 を足す（表示は、その歩の種を足す前の状態）",
        "毎歩の種 ＋ε C：全てのマスに毎歩 1/40960000 を足す（表示は、その歩の種を足す前の状態）",
        "毎歩の種 交互 A：全てのマスに ＋1/10000 と −1/10000 を 1 歩ごとに入れ替えて足す（表示は、その歩の種を足す前の状態）",
        "毎歩の種 交互 B：全てのマスに ＋1/640000 と −1/640000 を 1 歩ごとに入れ替えて足す（表示は、その歩の種を足す前の状態）",
        "毎歩の種 交互 C：全てのマスに ＋1/40960000 と −1/40960000 を 1 歩ごとに入れ替えて足す（表示は、その歩の種を足す前の状態）",
        "基準とのずれ (1)：全てのマスに安定な配列を置いた状態（基準）で、マス (0,0,0) だけ ×(1＋1/16)。球が大きいほどずれが大きい。赤は基準より大きい、緑は小さい",
        "基準とのずれ (2)：全てのマスに安定な配列を置いた状態（基準）で、マス (0,0,0) だけ ×(1＋1/1024)。球が大きいほどずれが大きい。赤は基準より大きい、緑は小さい",
        "基準とのずれ (3)：全てのマスに安定な配列を置いた状態（基準）で、マス (0,0,0) だけ ×(1＋1/640000)。球が大きいほどずれが大きい。赤は基準より大きい、緑は小さい",
        "基点＋ε (1)：種なし 2 の状態で 1 マスだけ ×(1＋1/16)。τ = 15414〜15423 で c が −2 から 0 に移る（τ = 15300〜15500 は毎歩）",
        "基点＋ε (2)：種なし 2 の状態で 1 マスだけ ×(1＋1/1024)。c は −2 のまま",
        "基点＋ε (3)：種なし 2 の状態で 1 マスだけ ×(1＋1/640000)。c は −2 のまま",
        "2×2×2 種あり：種なし 2 の状態で、区画 (0,0,0) のマス (6,0,6) の i・j・k 方向の隣の 3 マスだけ ×(1＋1/16)",
        "2×2×2 種あり：全てのマスに安定な配列を置いた状態で、マス (0,0,0) の i・j・k 方向の隣の 3 マスだけ ×(1＋1/16)",
    };

    private static readonly Color DockBg = new Color(0.05f, 0.06f, 0.09f, 0.94f);
    private static readonly Color TextCol = new Color(0.92f, 0.94f, 0.97f, 1f);
    private static readonly Color SubCol = new Color(0.66f, 0.70f, 0.78f, 1f);
    private static readonly Color BtnOn = new Color(0.23f, 0.51f, 0.96f, 1f);
    private static readonly Color BtnOff = new Color(0.22f, 0.25f, 0.32f, 1f);
    private static readonly Color BtnNone = new Color(0.12f, 0.13f, 0.17f, 1f);   // 走行の無い組み合わせ（押せない）

    private readonly Dictionary<string, IndexInfo> _indexes = new Dictionary<string, IndexInfo>();   // フォルダ名 -> 索引
    private bool _indexRequested, _indexLoaded;
    private int _sel = 1;                // Sizes の添字（初期は N = 64）
    private int _seed = 1;               // SeedNames の添字（初期は種 1）
    private int _frameIdx;
    private bool _auto = true;
    private float _autoTimer;
    private bool _loading;
    private bool _loggedFirstFrame;   // 進行状況のログは、N を選び直すたびに最初の 1 歩だけ出す
    private int _reqSerial;
    private float _cutoffS = 0.25f;      // カットオフ = AxisMaxBits * s^3（s = 0.25 で 32 ビット）
    private float _sizePct = 100f;

    private int _curN = 64, _curTau, _curCount, _curTotal, _shownCount;
    private ushort[] _ijk = new ushort[0];
    private float[] _dval = new float[0];
    private sbyte[] _sgn = new sbyte[0];
    private readonly int[] _hist = new int[Bins];
    private Texture2D _histTex;

    private GameObject _sceneRoot;
    private Material _pointMat;
    // 2026-12-17：メモリを減らす作り直し（iPhone で N = 512 の種なし 2、2,097,152 マスが落ちたため）。
    //   以前は全マスぶんの頂点と添字を C# の配列に持ち（1 マス約 136 バイト）、メッシュの中にも同じ大きさの写しがあった。
    //   今は 16,384 マスずつの小さいメッシュに分け、詰めた形式（1 頂点 16 バイト、添字は 16 ビット）で GPU に送り、
    //   送ったら手元の写しを捨てる（UploadMeshData(true)）。手元に残るのは 1 かたまりぶんの作業用の領域だけ。
    //   表示するマスと絵は変えていない。
    private const int ChunkCells = 16384;                    // 1 かたまりのマスの数（頂点 65,536 個。16 ビットの添字で足りる）
    [StructLayout(LayoutKind.Sequential)] private struct VtxH { public ushort x, y, z, w; public sbyte cx, cy, sg, pad; public float d; }       // 16 バイト
    [StructLayout(LayoutKind.Sequential)] private struct VtxF { public float x, y, z; public float cx, cy, sg, pad; public float d; }           // 32 バイト（半精度が使えない環境用）
    private static readonly VertexAttributeDescriptor[] LayoutH =
    {
        new VertexAttributeDescriptor(VertexAttribute.Position, VertexAttributeFormat.Float16, 4),
        new VertexAttributeDescriptor(VertexAttribute.TexCoord0, VertexAttributeFormat.SNorm8, 4),
        new VertexAttributeDescriptor(VertexAttribute.TexCoord1, VertexAttributeFormat.Float32, 1),
    };
    private static readonly VertexAttributeDescriptor[] LayoutF =
    {
        new VertexAttributeDescriptor(VertexAttribute.Position, VertexAttributeFormat.Float32, 3),
        new VertexAttributeDescriptor(VertexAttribute.TexCoord0, VertexAttributeFormat.Float32, 4),
        new VertexAttributeDescriptor(VertexAttribute.TexCoord1, VertexAttributeFormat.Float32, 1),
    };
    private const MeshUpdateFlags NoChecks = MeshUpdateFlags.DontRecalculateBounds | MeshUpdateFlags.DontValidateIndices | MeshUpdateFlags.DontNotifyMeshUsers;
    private Transform _cellsRoot;
    private readonly List<MeshFilter> _chunkFilters = new List<MeshFilter>();
    private readonly List<Mesh> _chunkMeshes = new List<Mesh>();
    private bool _halfOk, _loggedMeshFormat;
    private readonly List<Transform> _billboards = new List<Transform>();

    private RectTransform _uiContainer;
    private readonly List<Image> _sizeBtnImages = new List<Image>();
    private readonly List<TextMeshProUGUI> _sizeBtnLabels = new List<TextMeshProUGUI>();
    private readonly List<Image> _seedBtnImages = new List<Image>();
    private readonly List<Button> _seedBtns = new List<Button>();
    private readonly List<TextMeshProUGUI> _seedBtnLabels = new List<TextMeshProUGUI>();
    private Image _autoBtnImage;
    private TextMeshProUGUI _autoBtnLabel, _tauLabel, _countLabel, _cutoffLabel, _sizeLabel, _noteLabel;
    private Slider _tauSlider, _cutoffSlider, _sizeSlider;
    private RectTransform _cutoffMarker;
    private bool _suppress;

    private Camera _camera;
    private TMP_FontAsset _font;
    private bool _active;

    private float CutoffBits { get { float s = Mathf.Max(_cutoffS, 0.02f); return AxisMaxBits * s * s * s; } }
    private string CurFolder { get { return FolderOf(_sel, _seed); } }
    private string FolderOf(int size, int seed) { return seed < Folders.GetLength(1) ? Folders[size, seed] : null; }
    private IndexInfo CurIndex { get { IndexInfo x; string f = CurFolder; return f != null && _indexes.TryGetValue(f, out x) ? x : null; } }

    public void Activate(RectTransform panelRoot, Camera mainCamera, TMP_FontAsset font)
    {
        _camera = mainCamera;
        _font = font;
        _active = true;
        Debug.Log("[TriState] Activate");

        if (_camera != null)
        {
            _camera.clearFlags = CameraClearFlags.SolidColor;
            _camera.backgroundColor = new Color(0.02f, 0.02f, 0.035f, 1f);
            _camera.nearClipPlane = 0.02f;
            var urpData = _camera.GetUniversalAdditionalCameraData();
            if (urpData != null) urpData.renderPostProcessing = false;
            var orbit = _camera.GetComponent<OrbitCameraController>();
            if (orbit == null) orbit = _camera.gameObject.AddComponent<OrbitCameraController>();
            // 2026-12-14：拡大の下限を 0.15 から 0.002 に下げた（N = 512 のマスの間隔は 1/512 ≒ 0.002）。
            // 残ったマスが 1 区画の 8 個だけの歩で、8 個を見分けられるところまで寄るため。
            orbit.minDistance = 0.002f;
            orbit.maxDistance = 14f;
            orbit.proportionalZoom = true;
            Vector3 off; float dist;
            DefaultView(out off, out dist);
            orbit.SetView(35f, 22f, dist, off);
            _viewW = Screen.width; _viewH = Screen.height;
        }

        if (_sceneRoot == null) BuildScene3D();
        _sceneRoot.SetActive(true);
        if (_uiContainer == null) BuildUI(panelRoot);
        _uiContainer.gameObject.SetActive(true);

        Debug.Log("[TriState] scene and UI ready");
        _auto = true;
        _autoTimer = 0f;
        RefreshButtons();
        if (!_indexRequested)
        {
            _indexRequested = true;
            StartCoroutine(LoadIndexes());
        }
        else if (_indexLoaded)
        {
            RequestFrame();
        }
    }

    public void Deactivate()
    {
        _active = false;
        _reqSerial++;
        _loading = false;
        if (_sceneRoot != null) _sceneRoot.SetActive(false);
        if (_uiContainer != null) _uiContainer.gameObject.SetActive(false);
    }

    private void Update()
    {
        if (!_active) return;
        if (Screen.width != _viewW || Screen.height != _viewH) ResetView();   // 画面の形が変わったら置き直す
        if (_camera != null)
        {
            Quaternion camRot = _camera.transform.rotation;
            for (int i = 0; i < _billboards.Count; i++) _billboards[i].rotation = camRot;
        }
        if (_pointMat != null)
        {
            _pointMat.SetFloat("_Cutoff", CutoffBits);
            _pointMat.SetFloat("_Radius", 0.5f / Mathf.Max(1, _curN) * _sizePct / 100f);
        }
        var ix = CurIndex;
        if (_auto && _indexLoaded && !_loading && ix != null && ix.frames.Length > 1)
        {
            _autoTimer += Time.deltaTime;
            float wait = (_frameIdx == ix.frames.Length - 1) ? AutoInterval * 4f : AutoInterval;
            if (_autoTimer >= wait)
            {
                _autoTimer = 0f;
                _frameIdx = (_frameIdx + 1) % ix.frames.Length;
                RequestFrame();
            }
        }
    }

    // ---------------------------------------------------------------- データ

    private static string Url(string rel)
    {
        string u = Application.streamingAssetsPath + "/" + rel;
        if (!u.Contains("://")) u = "file://" + u;
        return u;
    }

    // 2026-12-14：ブラウザが古いデータを使い続けないようにする（木原さんの指摘）。
    //   索引（index.json、小さい）は URL に現在の時刻を付けて、毎回サーバから取り直す。
    //   歩のデータは URL に「入力の状態ファイルの sha256 の先頭 12 桁と成分数」を付ける。
    //   データを作り直して中身が変われば URL が変わるので取り直し、変わらなければブラウザの保存分を使う。
    private static string Fresh(string url)
    {
        if (url.StartsWith("file://")) return url;     // エディタなど、ファイルから直接読むときは付けない
        return url + "?t=" + DateTime.UtcNow.Ticks;
    }

    private static string FrameUrl(string folder, FrameInfo fi)
    {
        string sha = string.IsNullOrEmpty(fi.source_sha256) ? "0" : fi.source_sha256.Substring(0, Mathf.Min(12, fi.source_sha256.Length));
        string url = Url("tri_states/" + folder + "/" + fi.file);
        if (url.StartsWith("file://")) return url;
        return url + "?v=" + sha + "_" + fi.count;
    }

    private IEnumerator LoadIndexes()
    {
        foreach (string folder in Folders)
        {
            if (folder == null) continue;
            using (var rq = UnityWebRequest.Get(Fresh(Url("tri_states/" + folder + "/index.json"))))
            {
                yield return rq.SendWebRequest();
                if (rq.result == UnityWebRequest.Result.Success)
                {
                    _indexes[folder] = JsonUtility.FromJson<IndexInfo>(rq.downloadHandler.text);
                }
                else
                {
                    Debug.LogWarning("[TriState] index.json を読めません: " + folder + " " + rq.error);
                }
            }
        }
        _indexLoaded = true;
        Debug.Log("[TriState] index loaded: " + _indexes.Count);
        if (_active) RequestFrame();
    }

    private void RequestFrame()
    {
        var ix = CurIndex;
        if (ix == null || ix.frames == null || ix.frames.Length == 0)
        {
            _curCount = 0; _curTotal = 0; _shownCount = 0; _curN = Sizes[_sel];
            ClearMeshes();
            Array.Clear(_hist, 0, Bins);
            UpdateHistTexture();
            SyncUI();
            if (_tauLabel != null) _tauLabel.text = _indexLoaded ? "データがありません" : "読み込み中";
            return;
        }
        _frameIdx = Mathf.Clamp(_frameIdx, 0, ix.frames.Length - 1);
        _reqSerial++;
        _loading = true;
        SyncUI();
        StartCoroutine(LoadFrame(ix, CurFolder, _frameIdx, _reqSerial));
    }

    private IEnumerator LoadFrame(IndexInfo ix, string folder, int idx, int serial)
    {
        var fi = ix.frames[idx];
        using (var rq = UnityWebRequest.Get(FrameUrl(folder, fi)))
        {
            yield return rq.SendWebRequest();
            if (serial != _reqSerial) yield break;
            if (rq.result != UnityWebRequest.Result.Success)
            {
                Debug.LogWarning("[TriState] 歩のデータを読めません: " + fi.file + " " + rq.error);
                _loading = false;
                if (_tauLabel != null) _tauLabel.text = "データがありません";
                yield break;
            }
            byte[] buf = rq.downloadHandler.data;
            bool first = !_loggedFirstFrame;
            if (first) Debug.Log("[TriState] frame downloaded: " + fi.file + " " + buf.Length + " bytes");
            if (buf.Length > 2 && buf[0] == 0x1f && buf[1] == 0x8b) buf = Gunzip(buf);
            if (first) Debug.Log("[TriState] frame expanded: " + buf.Length + " bytes");
            ParseFrame(buf, fi);
            if (first) Debug.Log("[TriState] frame shown: N=" + _curN + " tau=" + _curTau + " cells=" + _curCount);
            _loggedFirstFrame = true;
        }
        _loading = false;
        SyncUI();
    }

    private static byte[] Gunzip(byte[] src)
    {
        using (var input = new MemoryStream(src))
        using (var gz = new GZipStream(input, CompressionMode.Decompress))
        using (var output = new MemoryStream(src.Length * 4))
        {
            gz.CopyTo(output);
            return output.ToArray();
        }
    }

    private void ParseFrame(byte[] buf, FrameInfo fi)
    {
        if (buf.Length < 20 || buf[0] != (byte)'T' || buf[1] != (byte)'R' || buf[2] != (byte)'I' || buf[3] != (byte)'V')
        {
            Debug.LogWarning("[TriState] ファイルの形式が違います: " + fi.file);
            return;
        }
        _curN = BitConverter.ToInt32(buf, 4);
        _curTau = BitConverter.ToInt32(buf, 8);
        _curCount = BitConverter.ToInt32(buf, 12);
        _curTotal = Mathf.Max(fi.count_total, _curCount);
        int n = _curCount;
        if (_ijk.Length < n * 3) { _ijk = new ushort[n * 3]; _dval = new float[n]; _sgn = new sbyte[n]; }
        int off = 20;
        Buffer.BlockCopy(buf, off, _ijk, 0, n * 6); off += n * 6;
        Buffer.BlockCopy(buf, off, _dval, 0, n * 4); off += n * 4;
        Buffer.BlockCopy(buf, off, _sgn, 0, n);

        // 分布（帯）。横軸は s = (d / AxisMaxBits)^(1/3) を等分した升。書き出しで落とした分は右端の升に数える
        Array.Clear(_hist, 0, Bins);
        for (int c = 0; c < n; c++)
        {
            float s = Mathf.Pow(Mathf.Min(_dval[c], AxisMaxBits) / AxisMaxBits, 1f / 3f);
            int b = Mathf.Min(Bins - 1, (int)(s * Bins));
            _hist[b]++;
        }
        _hist[Bins - 1] += _curTotal - _curCount;
        UpdateHistTexture();
        BuildMesh();
        CountShown();
    }

    private void UpdateHistTexture()
    {
        if (_histTex == null) return;
        int mx = 1;
        for (int b = 0; b < Bins; b++) if (_hist[b] > mx) mx = _hist[b];
        float lmx = Mathf.Log(1f + mx);
        var px = new Color32[Bins];
        for (int b = 0; b < Bins; b++)
        {
            float v = _hist[b] > 0 ? 0.20f + 0.80f * Mathf.Log(1f + _hist[b]) / lmx : 0f;
            byte g = (byte)(255f * v);
            px[b] = new Color32(g, g, g, 255);
        }
        _histTex.SetPixels32(px);
        _histTex.Apply(false);
    }

    // 表示中のマス（d がカットオフ以下）の重心を視点の中心にし、その広がりが画面に収まる距離まで寄る。
    // 位置は配列の添字そのもの。添字を場所や距離と読む意図はない（見るための操作）。
    private void FocusOnShownCells()
    {
        if (_camera == null || _curCount <= 0) return;
        var orbit = _camera.GetComponent<OrbitCameraController>();
        if (orbit == null) return;
        float cutoff = CutoffBits;
        float inv = 1f / _curN;
        double sx = 0, sy = 0, sz = 0; int m = 0;
        var lo = new Vector3(float.MaxValue, float.MaxValue, float.MaxValue);
        var hi = new Vector3(float.MinValue, float.MinValue, float.MinValue);
        for (int c = 0; c < _curCount; c++)
        {
            if (_dval[c] > cutoff) continue;
            var p = new Vector3((_ijk[c * 3] + 0.5f) * inv - 0.5f, (_ijk[c * 3 + 1] + 0.5f) * inv - 0.5f, (_ijk[c * 3 + 2] + 0.5f) * inv - 0.5f);
            sx += p.x; sy += p.y; sz += p.z; m++;
            lo = Vector3.Min(lo, p); hi = Vector3.Max(hi, p);
        }
        if (m == 0) return;
        var center = new Vector3((float)(sx / m), (float)(sy / m), (float)(sz / m));
        float extent = Mathf.Max((hi - lo).magnitude, inv);
        orbit.targetOffset = center;
        orbit.distance = Mathf.Clamp(extent * 4f, orbit.minDistance, orbit.maxDistance);
    }

    private void ResetView()
    {
        if (_camera == null) return;
        var orbit = _camera.GetComponent<OrbitCameraController>();
        if (orbit == null) return;
        Vector3 off; float dist;
        DefaultView(out off, out dist);
        orbit.targetOffset = off;
        orbit.distance = dist;
        _viewW = Screen.width; _viewH = Screen.height;
    }

    // 2026-12-18：画面の縦横比で、立方体の置き場所を決める。
    // 縦長（スマホの縦持ち）は今までどおり。横長は下のドックが画面の高さの半分近くを占めるので、
    // ドックとタブの間の空いた帯の中央に立方体が来るように、視点の中心を下げ、帯に収まる距離にする。
    private int _viewW, _viewH;
    private void DefaultView(out Vector3 offset, out float dist)
    {
        offset = new Vector3(0f, -0.28f, 0f); dist = 3.6f;
        if (_camera == null || Screen.height <= 0 || Screen.width <= Screen.height) return;
        float scale = 1f;
        if (_uiContainer != null) { var cv = _uiContainer.GetComponentInParent<Canvas>(); if (cv != null) scale = cv.scaleFactor; }
        else scale = Mathf.Lerp(Screen.width / 1280f, Screen.height / 720f, 0.5f);
        float dockFrac = Mathf.Clamp01(DockHeight * scale / Screen.height);
        float topFrac = Mathf.Clamp01(96f * scale / Screen.height);     // タブと上の 2 行
        float free = Mathf.Max(1f - dockFrac - topFrac, 0.15f);
        float t = Mathf.Tan(_camera.fieldOfView * 0.5f * Mathf.Deg2Rad);
        dist = Mathf.Clamp(0.95f / (free * t), 2.4f, 14f);
        offset = new Vector3(0f, -(dockFrac - topFrac) * dist * t, 0f);
    }

    private void ClearMeshes()
    {
        foreach (var m in _chunkMeshes) if (m != null) Destroy(m);
        _chunkMeshes.Clear();
        foreach (var f in _chunkFilters) { f.sharedMesh = null; f.gameObject.SetActive(false); }
    }

    private void OnDestroy()
    {
        foreach (var m in _chunkMeshes) if (m != null) Destroy(m);
        _chunkMeshes.Clear();
    }

    // 位置は (添字 + 0.5) / N - 0.5 で、1/1024 の整数倍（N = 512 まで）。半精度（仮数 11 ビット）で誤差なく表せる。
    private void BuildMesh()
    {
        ClearMeshes();
        if (_cellsRoot == null) return;
        int n = _curCount;
        float inv = 1f / _curN;
        bool half = _halfOk;
        if (!_loggedMeshFormat) { Debug.Log("[TriState] mesh format: " + (half ? "half 16 bytes" : "float 32 bytes") + " per vertex, chunks of " + ChunkCells); _loggedMeshFormat = true; }
        var idx = new NativeArray<ushort>(ChunkCells * 6, Allocator.Persistent, NativeArrayOptions.UninitializedMemory);
        for (int q = 0; q < ChunkCells; q++)
        {
            int v = q * 4, t = q * 6;
            idx[t] = (ushort)v; idx[t + 1] = (ushort)(v + 1); idx[t + 2] = (ushort)(v + 2);
            idx[t + 3] = (ushort)v; idx[t + 4] = (ushort)(v + 2); idx[t + 5] = (ushort)(v + 3);
        }
        var bufH = half ? new NativeArray<VtxH>(ChunkCells * 4, Allocator.Persistent, NativeArrayOptions.UninitializedMemory) : default(NativeArray<VtxH>);
        var bufF = half ? default(NativeArray<VtxF>) : new NativeArray<VtxF>(ChunkCells * 4, Allocator.Persistent, NativeArrayOptions.UninitializedMemory);
        ushort one = Mathf.FloatToHalf(1f);
        int w = 0, chunk = 0;
        for (int c = 0; c < n; c++)
        {
            float d = _dval[c];
            if (d <= AxisMaxBits)
            {
                float px = (_ijk[c * 3] + 0.5f) * inv - 0.5f, py = (_ijk[c * 3 + 1] + 0.5f) * inv - 0.5f, pz = (_ijk[c * 3 + 2] + 0.5f) * inv - 0.5f;
                sbyte sg = (sbyte)(_sgn[c] >= 0 ? 127 : -127);
                if (half)
                {
                    VtxH q; q.x = Mathf.FloatToHalf(px); q.y = Mathf.FloatToHalf(py); q.z = Mathf.FloatToHalf(pz); q.w = one; q.sg = sg; q.pad = 0; q.d = d;
                    q.cx = -127; q.cy = -127; bufH[w] = q;
                    q.cx = -127; q.cy = 127; bufH[w + 1] = q;
                    q.cx = 127; q.cy = 127; bufH[w + 2] = q;
                    q.cx = 127; q.cy = -127; bufH[w + 3] = q;
                }
                else
                {
                    VtxF q; q.x = px; q.y = py; q.z = pz; q.sg = _sgn[c] >= 0 ? 1f : -1f; q.pad = 0f; q.d = d;
                    q.cx = -1f; q.cy = -1f; bufF[w] = q;
                    q.cx = -1f; q.cy = 1f; bufF[w + 1] = q;
                    q.cx = 1f; q.cy = 1f; bufF[w + 2] = q;
                    q.cx = 1f; q.cy = -1f; bufF[w + 3] = q;
                }
                w += 4;
            }
            if (w == ChunkCells * 4 || (c == n - 1 && w > 0))
            {
                var mesh = new Mesh { name = "TriCells_" + chunk };
                var bounds = new Bounds(Vector3.zero, Vector3.one * 1.6f);
                int ni = w / 4 * 6;
                if (half) { mesh.SetVertexBufferParams(w, LayoutH); mesh.SetVertexBufferData(bufH, 0, 0, w, 0, NoChecks); }
                else { mesh.SetVertexBufferParams(w, LayoutF); mesh.SetVertexBufferData(bufF, 0, 0, w, 0, NoChecks); }
                mesh.SetIndexBufferParams(ni, IndexFormat.UInt16);
                mesh.SetIndexBufferData(idx, 0, 0, ni, NoChecks);
                mesh.subMeshCount = 1;
                var sm = new SubMeshDescriptor(0, ni, MeshTopology.Triangles);
                sm.firstVertex = 0; sm.vertexCount = w; sm.bounds = bounds;
                mesh.SetSubMesh(0, sm, NoChecks);
                mesh.bounds = bounds;
                mesh.UploadMeshData(true);          // GPU に送り、手元の写しを捨てる
                _chunkMeshes.Add(mesh);
                if (chunk >= _chunkFilters.Count)
                {
                    var go = new GameObject("Cells_" + chunk);
                    go.transform.SetParent(_cellsRoot, false);
                    var mf = go.AddComponent<MeshFilter>();
                    var mr = go.AddComponent<MeshRenderer>();
                    mr.sharedMaterial = _pointMat;
                    mr.shadowCastingMode = ShadowCastingMode.Off;
                    mr.receiveShadows = false;
                    _chunkFilters.Add(mf);
                }
                _chunkFilters[chunk].sharedMesh = mesh;
                _chunkFilters[chunk].gameObject.SetActive(true);
                chunk++; w = 0;
            }
        }
        idx.Dispose();
        if (half) bufH.Dispose(); else bufF.Dispose();
    }

    private void CountShown()
    {
        float cut = CutoffBits;
        int k = 0;
        for (int c = 0; c < _curCount; c++) if (_dval[c] <= cut) k++;
        _shownCount = k;
    }

    // ---------------------------------------------------------------- 3D

    private void BuildScene3D()
    {
        _sceneRoot = new GameObject("TriState3DScene");

        var go = new GameObject("Cells");
        go.transform.SetParent(_sceneRoot.transform, false);
        _cellsRoot = go.transform;
        _halfOk = SystemInfo.SupportsVertexAttributeFormat(VertexAttributeFormat.Float16, 4)
               && SystemInfo.SupportsVertexAttributeFormat(VertexAttributeFormat.SNorm8, 4);
        Shader sh = Resources.Load<Shader>("TriPointSphereURP");
        if (sh == null) sh = Shader.Find("Custom/TriPointSphereURP");
        _pointMat = new Material(sh);

        // 枠（立方体の 12 本の辺）
        var boxGo = new GameObject("Box");
        boxGo.transform.SetParent(_sceneRoot.transform, false);
        var bmf = boxGo.AddComponent<MeshFilter>();
        var bmr = boxGo.AddComponent<MeshRenderer>();
        Material lineMat = Resources.Load<Material>("Materials/VertexColorUnlit");
        if (lineMat == null) lineMat = new Material(Shader.Find("Custom/VertexColorUnlit"));
        bmr.sharedMaterial = lineMat;
        var v = new List<Vector3>();
        var cols = new List<Color>();
        var idx = new List<int>();
        for (int c = 0; c < 8; c++)
        {
            v.Add(new Vector3((c & 1) - 0.5f, ((c >> 1) & 1) - 0.5f, ((c >> 2) & 1) - 0.5f));
            cols.Add(new Color(0.55f, 0.58f, 0.66f, 0.9f));
        }
        for (int c = 0; c < 8; c++)
            for (int b = 0; b < 3; b++)
                if ((c & (1 << b)) == 0) { idx.Add(c); idx.Add(c | (1 << b)); }
        var box = new Mesh { name = "TriBox" };
        box.SetVertices(v);
        box.SetColors(cols);
        box.SetIndices(idx, MeshTopology.Lines, 0);
        box.RecalculateBounds();
        bmf.sharedMesh = box;

        AddAxisLabel(new Vector3(0.58f, -0.5f, -0.5f), "i");
        AddAxisLabel(new Vector3(-0.5f, 0.58f, -0.5f), "j");
        AddAxisLabel(new Vector3(-0.5f, -0.5f, 0.58f), "k");
    }

    private void AddAxisLabel(Vector3 pos, string text)
    {
        var go = new GameObject("Axis_" + text);
        go.transform.SetParent(_sceneRoot.transform, false);
        go.transform.localPosition = pos;
        var tmp = go.AddComponent<TextMeshPro>();
        if (_font != null) tmp.font = _font;
        tmp.text = text;
        tmp.fontSize = 0.9f;
        tmp.color = TextCol;
        tmp.alignment = TextAlignmentOptions.Center;
        tmp.rectTransform.sizeDelta = new Vector2(0.4f, 0.2f);
        _billboards.Add(go.transform);
    }

    // ---------------------------------------------------------------- UI

    private void BuildUI(RectTransform panelRoot)
    {
        var containerGo = new GameObject("TriStateUI", typeof(RectTransform));
        _uiContainer = containerGo.GetComponent<RectTransform>();
        _uiContainer.SetParent(panelRoot, false);
        Stretch(_uiContainer, 0f, 0f, 0f, 0f);

        var hint = CreateTMP(_uiContainer, "Hint", "赤 = プラス、緑 = マイナス    ドラッグ: 回転 / ホイール: 拡大縮小", 13,
            TextAlignmentOptions.Left, SubCol);
        var hintRt = hint.rectTransform;
        hintRt.anchorMin = new Vector2(0f, 1f); hintRt.anchorMax = new Vector2(1f, 1f); hintRt.pivot = new Vector2(0.5f, 1f);
        hintRt.offsetMin = new Vector2(14f, -30f); hintRt.offsetMax = new Vector2(-14f, -6f);

        // 2026-12-14：視点の中心を、表示中のマスの重心へ移すボタンと、全体へ戻すボタン。
        // 回転と拡大縮小の中心が箱の中央のままだと、端の区画に残ったマスへ寄れないため。
        {
            TextMeshProUGUI d1, d2;
            CreateButton(_uiContainer, "表示中のマスに寄る", 14f, 170f, 34f, 30f, out d1, FocusOnShownCells);
            CreateButton(_uiContainer, "全体", 190f, 70f, 34f, 30f, out d2, ResetView);
        }

        var dockGo = new GameObject("BottomDock", typeof(RectTransform), typeof(Image));
        var dock = dockGo.GetComponent<RectTransform>();
        dock.SetParent(_uiContainer, false);
        dock.anchorMin = new Vector2(0f, 0f); dock.anchorMax = new Vector2(1f, 0f); dock.pivot = new Vector2(0.5f, 0f);
        dock.sizeDelta = new Vector2(0f, DockHeight);
        dock.anchoredPosition = Vector2.zero;
        dockGo.GetComponent<Image>().color = DockBg;

        const float L = 190f, R = 236f;   // スライダーと帯の左端・右端の余白

        // 1 段目: N の選択と、種の入れ方の選択（2026-12-14 に種の選択を足した）
        for (int i = 0; i < Sizes.Length; i++)
        {
            int captured = i;
            TextMeshProUGUI dummy;
            var img = CreateButton(dock, "N = " + Sizes[i], 12f + i * 90f, 84f, 8f, 30f, out dummy,
                () => { if (_sel != captured && HasSize(captured)) Select(captured, _seed); });
            _sizeBtnImages.Add(img);
            _sizeBtnLabels.Add(dummy);
        }
        for (int i = 0; i < Folders.GetLength(1); i++)
        {
            int captured = i;
            TextMeshProUGUI lab;
            bool row1 = i < FirstRowSeeds;
            bool row3 = i >= FirstDisp && i < FirstBase;
            bool row4 = i >= FirstBase && i < FirstSeeded;
            bool seeded = i >= FirstSeeded;
            var img = CreateButton(dock, SeedNames[i], seeded ? 382f : row1 ? 300f + i * 90f : row4 ? 112f + (i - FirstBase) * 90f : row3 ? 112f + (i - FirstDisp) * 90f : 112f + (i - FirstRowSeeds) * 90f, seeded ? 264f : 84f, seeded ? 84f + (i - FirstSeeded) * 38f : row1 ? 8f : row4 ? 122f : row3 ? 84f : 46f, 30f, out lab,
                () => { if (_seed != captured && FolderOf(_sel, captured) != null) Select(_sel, captured); });
            _seedBtnImages.Add(img);
            _seedBtns.Add(img.GetComponent<Button>());
            _seedBtnLabels.Add(lab);
        }

        var everyCap = CreateTMP(dock, "EveryCap", "毎歩の種", 15, TextAlignmentOptions.Left, TextCol);
        PlaceLeft(everyCap.rectTransform, 12f, 96f, 46f, 30f);
        var dispCap = CreateTMP(dock, "DispCap", "基準とのずれ", 15, TextAlignmentOptions.Left, TextCol);
        PlaceLeft(dispCap.rectTransform, 12f, 96f, 84f, 30f);
        var baseCap = CreateTMP(dock, "BaseCap", "基点＋ε", 15, TextAlignmentOptions.Left, TextCol);
        PlaceLeft(baseCap.rectTransform, 12f, 96f, 122f, 30f);

        // 3 段目: Auto、τ のスライダー
        const float Y = RowShift;
        _autoBtnImage = CreateButton(dock, "Auto", 12f, 100f, Y + 8f, 34f, out _autoBtnLabel,
            () => { _auto = !_auto; _autoTimer = 0f; RefreshButtons(); });
        var tauCap = CreateTMP(dock, "TauCap", "τ", 17, TextAlignmentOptions.Center, TextCol);
        PlaceLeft(tauCap.rectTransform, L - 30f, 22f, Y + 8f, 34f);
        _tauSlider = CreateSlider(dock);
        PlaceStretch((RectTransform)_tauSlider.transform, L, R, Y + 11f, 28f);
        _tauSlider.wholeNumbers = true;
        _tauSlider.onValueChanged.AddListener(val =>
        {
            if (_suppress) return;
            _auto = false;
            RefreshButtons();
            _frameIdx = Mathf.RoundToInt(val);
            RequestFrame();
        });
        _tauLabel = CreateTMP(dock, "TauLabel", "読み込み中", 16, TextAlignmentOptions.Left, TextCol);
        PlaceRight(_tauLabel.rectTransform, 10f, R - 20f, Y + 8f, 34f);

        // 3 段目: 分布の帯（横軸 d、左が最大、右へ行くほど小さい）
        var histCap = CreateTMP(dock, "HistCap", "値の大きさの分布", 15, TextAlignmentOptions.Left, TextCol);
        PlaceLeft(histCap.rectTransform, 12f, L - 16f, Y + 48f, 22f);
        var histSub = CreateTMP(dock, "HistSub", "最大から何ビット下か", 12, TextAlignmentOptions.Left, SubCol);
        PlaceLeft(histSub.rectTransform, 12f, L - 16f, Y + 71f, 18f);
        var histGo = new GameObject("Hist", typeof(RectTransform), typeof(RawImage));
        var histRt = histGo.GetComponent<RectTransform>();
        histRt.SetParent(dock, false);
        PlaceStretch(histRt, L, R, Y + 48f, 22f);
        _histTex = new Texture2D(Bins, 1, TextureFormat.RGBA32, false, true);
        _histTex.filterMode = FilterMode.Point;
        _histTex.wrapMode = TextureWrapMode.Clamp;
        histGo.GetComponent<RawImage>().texture = _histTex;
        UpdateHistTexture();
        var markGo = new GameObject("CutoffMarker", typeof(RectTransform), typeof(Image));
        _cutoffMarker = markGo.GetComponent<RectTransform>();
        _cutoffMarker.SetParent(histRt, false);
        _cutoffMarker.sizeDelta = new Vector2(2f, 28f);
        markGo.GetComponent<Image>().color = new Color(1f, 0.85f, 0.1f, 1f);
        markGo.GetComponent<Image>().raycastTarget = false;
        _countLabel = CreateTMP(dock, "CountLabel", "", 15, TextAlignmentOptions.Left, TextCol);
        PlaceRight(_countLabel.rectTransform, 10f, R - 20f, Y + 46f, 26f);

        // 目盛り
        var tickGo = new GameObject("Ticks", typeof(RectTransform));
        var tickRt = tickGo.GetComponent<RectTransform>();
        tickRt.SetParent(dock, false);
        PlaceStretch(tickRt, L, R, Y + 71f, 18f);
        float[] ticks = { 0f, 8f, 32f, 64f, 128f, 256f, 512f, 1024f, 2048f };
        foreach (float t in ticks)
        {
            float s = Mathf.Pow(t / AxisMaxBits, 1f / 3f);
            bool last = t >= AxisMaxBits;
            var lab = CreateTMP(tickRt, "Tick" + t, t == 0f ? "最大" : "-" + t, 12,
                last ? TextAlignmentOptions.Right : TextAlignmentOptions.Left, SubCol);
            var rt = lab.rectTransform;
            rt.anchorMin = new Vector2(s, 0f); rt.anchorMax = new Vector2(s, 1f);
            rt.pivot = new Vector2(last ? 1f : 0f, 0.5f);
            rt.sizeDelta = new Vector2(60f, 0f);
            rt.anchoredPosition = Vector2.zero;
        }

        // 4 段目: カットオフ
        var cutCap = CreateTMP(dock, "CutCap", "カットオフ", 15, TextAlignmentOptions.Left, TextCol);
        PlaceLeft(cutCap.rectTransform, 12f, L - 16f, Y + 94f, 28f);
        _cutoffSlider = CreateSlider(dock);
        PlaceStretch((RectTransform)_cutoffSlider.transform, L, R, Y + 94f, 28f);
        _cutoffSlider.minValue = 0f; _cutoffSlider.maxValue = 1f; _cutoffSlider.value = _cutoffS;
        _cutoffSlider.onValueChanged.AddListener(val => { _cutoffS = val; CountShown(); SyncUI(); });
        _cutoffLabel = CreateTMP(dock, "CutLabel", "", 15, TextAlignmentOptions.Left, TextCol);
        PlaceRight(_cutoffLabel.rectTransform, 10f, R - 20f, Y + 94f, 28f);

        // 5 段目: 球の大きさ
        var sizeCap = CreateTMP(dock, "SizeCap", "球の大きさ", 15, TextAlignmentOptions.Left, TextCol);
        PlaceLeft(sizeCap.rectTransform, 12f, L - 16f, Y + 124f, 28f);
        _sizeSlider = CreateSlider(dock);
        PlaceStretch((RectTransform)_sizeSlider.transform, L, R, Y + 124f, 28f);
        _sizeSlider.minValue = 10f; _sizeSlider.maxValue = 400f; _sizeSlider.value = _sizePct;
        _sizeSlider.onValueChanged.AddListener(val => { _sizePct = val; SyncUI(); });
        _sizeLabel = CreateTMP(dock, "SizeLabel", "", 15, TextAlignmentOptions.Left, TextCol);
        PlaceRight(_sizeLabel.rectTransform, 10f, R - 20f, Y + 124f, 28f);

        _noteLabel = CreateTMP(dock, "Note", "", 12, TextAlignmentOptions.Left, SubCol);
        PlaceStretch(_noteLabel.rectTransform, 12f, 12f, Y + 156f, 20f);

        RefreshButtons();
        SyncUI();
    }

    // N と種の入れ方を選び直す。選んだ N にその種の走行が無いときは、ある中でいちばん近いものへ移す
    // （N = 512 は種 2 と種なし 2 だけ。無いときは種 2 を先に探す）。τ は最初の歩に戻す。
    private void Select(int sel, int seed)
    {
        if (FolderOf(sel, seed) == null)
        {
            foreach (int k in new[] { 2, 1, 0, NoSeed2 }) if (Folders[sel, k] != null) { seed = k; break; }
        }
        if (seed >= FirstDisp && seed < FirstSeeded && _seed < FirstDisp && _cutoffS < 0.315f)
        {
            _cutoffS = 0.315f;      // 2026-12-18：基点＋ε は 34 ビット下の段まで見せる（カットオフ 64 ビット）。2026-12-19：基準とのずれも同じにした（ε が小さい走行は 32 ビットだとほとんど隠れる）
            if (_cutoffSlider != null) _cutoffSlider.SetValueWithoutNotify(_cutoffS);
        }
        _sel = sel; _seed = seed;
        _loggedFirstFrame = false; _frameIdx = 0; _autoTimer = 0f;
        RefreshButtons();
        RequestFrame();
    }

    // その N に走行が 1 つでもあるか（無ければ N のボタンも押せない）
    private bool HasSize(int size)
    {
        for (int k = 0; k < Folders.GetLength(1); k++) if (Folders[size, k] != null) return true;
        return false;
    }

    private void RefreshButtons()
    {
        for (int i = 0; i < _sizeBtnImages.Count; i++)
        {
            bool has = HasSize(i);
            _sizeBtnImages[i].color = !has ? BtnNone : (i == _sel ? BtnOn : BtnOff);
            _sizeBtnImages[i].GetComponent<Button>().interactable = has;
            _sizeBtnLabels[i].color = has ? Color.white : SubCol;
        }
        for (int i = 0; i < _seedBtnImages.Count; i++)
        {
            bool has = FolderOf(_sel, i) != null;
            _seedBtnImages[i].color = !has ? BtnNone : (i == _seed ? BtnOn : BtnOff);
            _seedBtns[i].interactable = has;
            _seedBtnLabels[i].color = has ? Color.white : SubCol;
        }
        if (_autoBtnImage != null) _autoBtnImage.color = _auto ? BtnOn : BtnOff;
        if (_autoBtnLabel != null) _autoBtnLabel.text = _auto ? "Auto ON" : "Auto OFF";
        if (_noteLabel != null)
            _noteLabel.text = "N = " + Sizes[_sel] + "：" + (_seed == NoSeed2 || _seed >= FirstDisp ? "" : TableNames[_sel] + "、") + SeedNotes[_seed] + "、512 ビット" + NoteTail;
    }

    private void SyncUI()
    {
        if (_uiContainer == null) return;
        var ix = CurIndex;
        int nFrames = ix != null && ix.frames != null ? ix.frames.Length : 1;
        _suppress = true;
        _tauSlider.minValue = 0;
        _tauSlider.maxValue = Mathf.Max(1, nFrames - 1);
        _tauSlider.value = _frameIdx;
        _tauSlider.interactable = nFrames > 1;
        _suppress = false;
        if (ix != null && ix.frames != null && ix.frames.Length > 0)
        {
            int tau = ix.frames[Mathf.Clamp(_frameIdx, 0, nFrames - 1)].tau;
            _tauLabel.text = "τ = " + tau + "   (" + (_frameIdx + 1) + " / " + nFrames + ")";
        }
        _countLabel.text = "マス " + _curTotal;
        _cutoffLabel.text = "-" + CutoffBits.ToString("F1") + "   表示 " + _shownCount;
        _sizeLabel.text = _sizePct.ToString("F0") + " %";
        float s = Mathf.Max(_cutoffS, 0.02f);
        _cutoffMarker.anchorMin = new Vector2(s, 0.5f);
        _cutoffMarker.anchorMax = new Vector2(s, 0.5f);
        _cutoffMarker.anchoredPosition = Vector2.zero;
    }

    private Image CreateButton(RectTransform parent, string text, float left, float width, float top, float height,
        out TextMeshProUGUI label, UnityEngine.Events.UnityAction onClick)
    {
        var go = new GameObject("Btn_" + text, typeof(RectTransform), typeof(Image), typeof(Button));
        var rt = go.GetComponent<RectTransform>();
        rt.SetParent(parent, false);
        PlaceLeft(rt, left, width, top, height);
        var img = go.GetComponent<Image>();
        img.color = BtnOff;
        go.GetComponent<Button>().onClick.AddListener(onClick);
        label = CreateTMP(rt, "Label", text, 15, TextAlignmentOptions.Center, Color.white);
        Stretch(label.rectTransform, 0f, 0f, 0f, 0f);
        label.raycastTarget = false;
        return img;
    }

    private TextMeshProUGUI CreateTMP(Transform parent, string name, string text, float size, TextAlignmentOptions align, Color color)
    {
        var go = new GameObject(name, typeof(RectTransform), typeof(TextMeshProUGUI));
        go.transform.SetParent(parent, false);
        var tmp = go.GetComponent<TextMeshProUGUI>();
        if (_font != null) tmp.font = _font;
        tmp.text = text;
        tmp.fontSize = size;
        tmp.alignment = align;
        tmp.color = color;
        tmp.textWrappingMode = TextWrappingModes.NoWrap;
        tmp.overflowMode = TextOverflowModes.Overflow;
        tmp.raycastTarget = false;
        return tmp;
    }

    private static void Stretch(RectTransform rt, float left, float right, float bottom, float top)
    {
        rt.anchorMin = Vector2.zero; rt.anchorMax = Vector2.one;
        rt.offsetMin = new Vector2(left, bottom); rt.offsetMax = new Vector2(-right, -top);
    }

    // ドックの上端から top、高さ height。左右は余白で指定
    private static void PlaceStretch(RectTransform rt, float left, float right, float top, float height)
    {
        rt.anchorMin = new Vector2(0f, 1f); rt.anchorMax = new Vector2(1f, 1f); rt.pivot = new Vector2(0.5f, 1f);
        rt.offsetMin = new Vector2(left, -(top + height)); rt.offsetMax = new Vector2(-right, -top);
    }

    private static void PlaceLeft(RectTransform rt, float left, float width, float top, float height)
    {
        rt.anchorMin = new Vector2(0f, 1f); rt.anchorMax = new Vector2(0f, 1f); rt.pivot = new Vector2(0f, 1f);
        rt.sizeDelta = new Vector2(width, height); rt.anchoredPosition = new Vector2(left, -top);
    }

    private static void PlaceRight(RectTransform rt, float right, float width, float top, float height)
    {
        rt.anchorMin = new Vector2(1f, 1f); rt.anchorMax = new Vector2(1f, 1f); rt.pivot = new Vector2(1f, 1f);
        rt.sizeDelta = new Vector2(width, height); rt.anchoredPosition = new Vector2(-right, -top);
    }

    private static Slider CreateSlider(Transform parent)
    {
        var rootGo = new GameObject("Slider", typeof(RectTransform), typeof(Slider));
        var rootRt = rootGo.GetComponent<RectTransform>();
        rootRt.SetParent(parent, false);

        var bgGo = new GameObject("Background", typeof(RectTransform), typeof(Image));
        var bgRt = bgGo.GetComponent<RectTransform>();
        bgRt.SetParent(rootRt, false);
        bgRt.anchorMin = new Vector2(0f, 0.42f); bgRt.anchorMax = new Vector2(1f, 0.58f);
        bgRt.offsetMin = Vector2.zero; bgRt.offsetMax = Vector2.zero;
        bgGo.GetComponent<Image>().color = new Color(0.36f, 0.39f, 0.46f, 1f);

        var handleArea = new GameObject("Handle Slide Area", typeof(RectTransform));
        var haRt = handleArea.GetComponent<RectTransform>();
        haRt.SetParent(rootRt, false);
        haRt.anchorMin = Vector2.zero; haRt.anchorMax = Vector2.one;
        haRt.offsetMin = Vector2.zero; haRt.offsetMax = Vector2.zero;

        var handleGo = new GameObject("Handle", typeof(RectTransform), typeof(Image));
        var handleRt = handleGo.GetComponent<RectTransform>();
        handleRt.SetParent(haRt, false);
        handleRt.sizeDelta = new Vector2(18f, 0f);
        handleGo.GetComponent<Image>().color = new Color(0.80f, 0.86f, 0.98f, 1f);

        var slider = rootGo.GetComponent<Slider>();
        slider.handleRect = handleRt;
        slider.targetGraphic = handleGo.GetComponent<Image>();
        slider.direction = Slider.Direction.LeftToRight;
        return slider;
    }
}
