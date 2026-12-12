// 三角形ループ積の状態 T_ijk（N x N x N の実数の配列）を 3D で見る（2026-12-12）。
//   - N = 8 / 64 / 512 を選ぶ。τ のスライダーは、状態が保存されている歩にだけ止まる。Auto で自動的に次の歩へ進む。
//   - 値のあるマス (i,j,k) に球を置く。赤がプラス、緑がマイナス。
//   - 下の帯は、その歩の値の大きさの分布（横軸 d = その歩の最大から何ビット下か、対数の軸）。
//     カットオフより小さいマスは 3D に出さない。球の半径 = 基準 x サイズ% x (1 - d / カットオフ)。
//   - 球の基準の半径はマスの間隔の半分（N = 8, 64, 512 で 1 : 1/8 : 1/64）。
// データは tools/export_states_for_unity_viewer_20261212.py が StreamingAssets/tri_states に書き出したもの。
using System;
using System.Collections.Generic;
using System.IO;
using UnityEngine;
using UnityEngine.Rendering;

public class TriStateViewer : MonoBehaviour
{
    [Serializable] public class FrameInfo { public int tau; public string file; public int count; public float dmax; public string source_sha256; }
    [Serializable] public class IndexInfo { public int N; public string desc; public string source_states; public float dmax; public FrameInfo[] frames; }

    const float AxisMaxBits = 2048f;   // 帯の右端（これより小さいマスは右端の升に入れ、3D には出さない）
    const int Bins = 256;
    const float PanelH = 168f;         // 下の操作パネルの高さ（GUI の単位）
    static readonly int[] Sizes = { 8, 64, 512 };
    static readonly string[] SizeLabels = { "N = 8", "N = 64", "N = 512" };

    readonly Dictionary<int, IndexInfo> indexes = new Dictionary<int, IndexInfo>();
    int sel = 1;                 // Sizes の添字（初期は N = 64）
    int frameIdx = 0;
    bool auto = true;
    float autoInterval = 0.6f;
    float autoTimer = 0f;
    float cutoffS = 0.25f;       // カットオフ = AxisMaxBits * s^3（s = 0.25 で 32 ビット）
    float sizePct = 100f;

    // いま表示している歩のデータ
    int curN, curTau, curCount, shownCount;
    ushort[] ijk = new ushort[0];
    float[] dval = new float[0];
    sbyte[] sgn = new sbyte[0];
    readonly int[] hist = new int[Bins];
    Texture2D histTex;
    string loadError = "";

    Mesh mesh;
    Material mat, lineMat;
    Vector3[] verts = new Vector3[0];
    Vector2[] uv0 = new Vector2[0];
    Vector2[] uv1 = new Vector2[0];
    int[] tris = new int[0];
    Mesh boxMesh;

    Camera cam;
    float yaw = 35f, pitch = 22f, dist = 3.7f;
    Vector3 target = Vector3.zero;

    Font jpFont;
    GUIStyle labelStyle, smallStyle;
    string shotPath = null;
    int shotCountdown = -1;

    float CutoffBits { get { return AxisMaxBits * cutoffS * cutoffS * cutoffS; } }

    void Start()
    {
        Application.targetFrameRate = 60;
        Application.runInBackground = true;
        cam = Camera.main;
        if (cam == null)
        {
            var go = new GameObject("Main Camera");
            go.tag = "MainCamera";
            cam = go.AddComponent<Camera>();
        }
        cam.clearFlags = CameraClearFlags.SolidColor;
        cam.backgroundColor = new Color(0.03f, 0.03f, 0.05f);
        cam.fieldOfView = 30f;
        cam.nearClipPlane = 0.01f;
        cam.farClipPlane = 100f;

        mat = new Material(Resources.Load<Shader>("TriPointSphere"));
        lineMat = new Material(Shader.Find("Hidden/Internal-Colored"));
        lineMat.SetInt("_ZWrite", 0);
        mesh = new Mesh();
        mesh.indexFormat = IndexFormat.UInt32;
        mesh.MarkDynamic();
        boxMesh = MakeBox();
        histTex = new Texture2D(Bins, 1, TextureFormat.RGBA32, false);
        histTex.filterMode = FilterMode.Point;
        histTex.wrapMode = TextureWrapMode.Clamp;

        foreach (int n in Sizes)
        {
            string p = Path.Combine(Application.streamingAssetsPath, "tri_states", "n" + n, "index.json");
            if (File.Exists(p)) indexes[n] = JsonUtility.FromJson<IndexInfo>(File.ReadAllText(p));
        }

        string[] args = Environment.GetCommandLineArgs();
        int wantTau = -1;
        for (int a = 0; a < args.Length - 1; a++)
        {
            if (args[a] == "--shot") { shotPath = args[a + 1]; auto = false; }
            if (args[a] == "--n") sel = Mathf.Max(0, Array.IndexOf(Sizes, int.Parse(args[a + 1])));
            if (args[a] == "--tau") wantTau = int.Parse(args[a + 1]);
            if (args[a] == "--cutoff") cutoffS = Mathf.Pow(Mathf.Clamp(float.Parse(args[a + 1]), 0.01f, AxisMaxBits) / AxisMaxBits, 1f / 3f);
        }
        if (wantTau >= 0 && indexes.ContainsKey(Sizes[sel]))
        {
            var fr = indexes[Sizes[sel]].frames;
            for (int f = 0; f < fr.Length; f++) if (fr[f].tau == wantTau) frameIdx = f;
        }
        LoadFrame();
        if (shotPath != null) shotCountdown = 8;
    }

    static Mesh MakeBox()
    {
        var m = new Mesh();
        var v = new List<Vector3>();
        var idx = new List<int>();
        for (int c = 0; c < 8; c++) v.Add(new Vector3((c & 1) - 0.5f, ((c >> 1) & 1) - 0.5f, ((c >> 2) & 1) - 0.5f));
        for (int c = 0; c < 8; c++)
            for (int b = 0; b < 3; b++)
                if ((c & (1 << b)) == 0) { idx.Add(c); idx.Add(c | (1 << b)); }
        m.SetVertices(v);
        m.SetIndices(idx.ToArray(), MeshTopology.Lines, 0);
        return m;
    }

    IndexInfo CurIndex { get { IndexInfo x; return indexes.TryGetValue(Sizes[sel], out x) ? x : null; } }

    void LoadFrame()
    {
        loadError = "";
        var ix = CurIndex;
        if (ix == null || ix.frames == null || ix.frames.Length == 0)
        {
            loadError = "データがありません: tri_states/n" + Sizes[sel];
            curCount = 0; shownCount = 0; mesh.Clear(); Array.Clear(hist, 0, Bins); UpdateHistTexture();
            return;
        }
        frameIdx = Mathf.Clamp(frameIdx, 0, ix.frames.Length - 1);
        var fi = ix.frames[frameIdx];
        byte[] buf = File.ReadAllBytes(Path.Combine(Application.streamingAssetsPath, "tri_states", "n" + ix.N, fi.file));
        if (buf.Length < 20 || buf[0] != (byte)'T' || buf[1] != (byte)'R' || buf[2] != (byte)'I' || buf[3] != (byte)'V')
        {
            loadError = "ファイルの形式が違います: " + fi.file;
            return;
        }
        curN = BitConverter.ToInt32(buf, 4);
        curTau = BitConverter.ToInt32(buf, 8);
        curCount = BitConverter.ToInt32(buf, 12);
        int n = curCount;
        if (ijk.Length < n * 3) { ijk = new ushort[n * 3]; dval = new float[n]; sgn = new sbyte[n]; }
        int off = 20;
        Buffer.BlockCopy(buf, off, ijk, 0, n * 6); off += n * 6;
        Buffer.BlockCopy(buf, off, dval, 0, n * 4); off += n * 4;
        Buffer.BlockCopy(buf, off, sgn, 0, n);

        // 分布（帯）。横軸は s = (d / AxisMaxBits)^(1/3) を等分した升
        Array.Clear(hist, 0, Bins);
        for (int c = 0; c < n; c++)
        {
            float s = Mathf.Pow(Mathf.Min(dval[c], AxisMaxBits) / AxisMaxBits, 1f / 3f);
            int b = Mathf.Min(Bins - 1, (int)(s * Bins));
            hist[b]++;
        }
        UpdateHistTexture();
        BuildMesh();
        CountShown();
    }

    void UpdateHistTexture()
    {
        int mx = 1;
        for (int b = 0; b < Bins; b++) if (hist[b] > mx) mx = hist[b];
        float lmx = Mathf.Log(1f + mx);
        var px = new Color32[Bins];
        for (int b = 0; b < Bins; b++)
        {
            float v = hist[b] > 0 ? 0.18f + 0.82f * Mathf.Log(1f + hist[b]) / lmx : 0f;
            byte g = (byte)(255f * v);
            px[b] = new Color32(g, g, g, 255);
        }
        histTex.SetPixels32(px);
        histTex.Apply(false);
    }

    void BuildMesh()
    {
        int n = curCount;
        int m = 0;
        for (int c = 0; c < n; c++) if (dval[c] <= AxisMaxBits) m++;
        if (verts.Length < m * 4)
        {
            verts = new Vector3[m * 4]; uv0 = new Vector2[m * 4]; uv1 = new Vector2[m * 4];
            tris = new int[m * 6];
            for (int q = 0; q < m; q++)
            {
                int v = q * 4, t = q * 6;
                tris[t] = v; tris[t + 1] = v + 1; tris[t + 2] = v + 2; tris[t + 3] = v; tris[t + 4] = v + 2; tris[t + 5] = v + 3;
                uv0[v] = new Vector2(-1, -1); uv0[v + 1] = new Vector2(-1, 1); uv0[v + 2] = new Vector2(1, 1); uv0[v + 3] = new Vector2(1, -1);
            }
        }
        float inv = 1f / curN;
        int w = 0;
        for (int c = 0; c < n; c++)
        {
            float d = dval[c];
            if (d > AxisMaxBits) continue;
            var p = new Vector3((ijk[c * 3] + 0.5f) * inv - 0.5f, (ijk[c * 3 + 1] + 0.5f) * inv - 0.5f, (ijk[c * 3 + 2] + 0.5f) * inv - 0.5f);
            var u = new Vector2(d, sgn[c]);
            verts[w] = p; verts[w + 1] = p; verts[w + 2] = p; verts[w + 3] = p;
            uv1[w] = u; uv1[w + 1] = u; uv1[w + 2] = u; uv1[w + 3] = u;
            w += 4;
        }
        mesh.Clear();
        mesh.SetVertices(verts, 0, m * 4);
        mesh.SetUVs(0, uv0, 0, m * 4);
        mesh.SetUVs(1, uv1, 0, m * 4);
        mesh.SetIndices(tris, 0, m * 6, MeshTopology.Triangles, 0, false);
        mesh.bounds = new Bounds(Vector3.zero, Vector3.one * 1.5f);
    }

    void CountShown()
    {
        float cut = CutoffBits;
        int k = 0;
        for (int c = 0; c < curCount; c++) if (dval[c] <= cut) k++;
        shownCount = k;
    }

    void Update()
    {
        var ix = CurIndex;
        if (auto && ix != null && ix.frames.Length > 1)
        {
            autoTimer += Time.deltaTime;
            float wait = (frameIdx == ix.frames.Length - 1) ? autoInterval * 4f : autoInterval;
            if (autoTimer >= wait)
            {
                autoTimer = 0f;
                frameIdx = (frameIdx + 1) % ix.frames.Length;
                LoadFrame();
            }
        }
        // 3D の表示は、下の操作パネルを除いた範囲にする
        float guiScale = Screen.dpi > 150f ? 2f : 1f;
        float frac = Mathf.Clamp01(PanelH * guiScale / Mathf.Max(1, Screen.height));
        cam.rect = new Rect(0f, frac, 1f, 1f - frac);
        Quaternion rot = Quaternion.Euler(pitch, yaw, 0f);
        cam.transform.position = target + rot * new Vector3(0f, 0f, -dist);
        cam.transform.rotation = rot;

        mat.SetFloat("_Cutoff", CutoffBits);
        mat.SetFloat("_Radius", 0.5f / Mathf.Max(1, curN) * sizePct / 100f);
        Graphics.DrawMesh(mesh, Matrix4x4.identity, mat, 0);
        lineMat.SetColor("_Color", new Color(0.45f, 0.45f, 0.5f, 1f));
        Graphics.DrawMesh(boxMesh, Matrix4x4.identity, lineMat, 0);

        if (shotCountdown > 0) shotCountdown--;
        else if (shotCountdown == 0) { ScreenCapture.CaptureScreenshot(shotPath); shotCountdown = -2; }
        else if (shotCountdown <= -2) { shotCountdown--; if (shotCountdown < -12) Application.Quit(); }
    }

    void InitStyles()
    {
        if (labelStyle != null) return;
        // Unity の組み込みフォント（無い字形は OS のフォントで補われる）
        jpFont = Resources.GetBuiltinResource<Font>("LegacyRuntime.ttf");
        labelStyle = new GUIStyle(GUI.skin.label) { font = jpFont, fontSize = 14 };
        labelStyle.normal.textColor = Color.white;
        smallStyle = new GUIStyle(labelStyle) { fontSize = 12 };
        smallStyle.normal.textColor = new Color(0.8f, 0.8f, 0.85f);
        GUI.skin.button.font = jpFont; GUI.skin.button.fontSize = 14;
        GUI.skin.toggle.font = jpFont; GUI.skin.toggle.fontSize = 14;
    }

    float Slider(Rect r, float v, float lo, float hi)
    {
        Color old = GUI.color;
        GUI.color = new Color(0.45f, 0.45f, 0.5f, 1f);
        GUI.DrawTexture(new Rect(r.x, r.y + 5f, r.width, 2f), Texture2D.whiteTexture);
        GUI.color = old;
        return GUI.HorizontalSlider(r, v, lo, hi);
    }

    void AxisLabel(Vector3 world, string text, float sc)
    {
        Vector3 sp = cam.WorldToScreenPoint(world);
        if (sp.z <= 0f) return;
        GUI.Label(new Rect(sp.x / sc - 6f, (Screen.height - sp.y) / sc - 10f, 60f, 22f), text, labelStyle);
    }

    void OnGUI()
    {
        InitStyles();
        float sc = Screen.dpi > 150f ? 2f : 1f;
        GUI.matrix = Matrix4x4.Scale(new Vector3(sc, sc, 1f));
        float W = Screen.width / sc, H = Screen.height / sc;
        Rect panel = new Rect(0f, H - PanelH, W, PanelH);
        var ix = CurIndex;

        AxisLabel(new Vector3(0.56f, -0.5f, -0.5f), "i", sc);
        AxisLabel(new Vector3(-0.5f, 0.56f, -0.5f), "j", sc);
        AxisLabel(new Vector3(-0.5f, -0.5f, 0.56f), "k", sc);

        GUI.Box(panel, GUIContent.none);
        float x0 = 14f, y = panel.y + 8f, fullW = W - 28f;

        // 1 段目: N の選択、Auto、τ のスライダー
        int newSel = GUI.Toolbar(new Rect(x0, y, 270f, 26f), sel, SizeLabels);
        if (newSel != sel) { sel = newSel; frameIdx = 0; autoTimer = 0f; LoadFrame(); }
        bool newAuto = GUI.Toggle(new Rect(x0 + 286f, y + 3f, 70f, 22f), auto, " Auto");
        if (newAuto != auto) { auto = newAuto; autoTimer = 0f; }
        int nFrames = ix != null ? ix.frames.Length : 1;
        float tauX = x0 + 362f, tauW = fullW - 362f - 150f;
        GUI.Label(new Rect(tauX, y + 2f, 20f, 22f), "τ", labelStyle);
        if (nFrames > 1)
        {
            int nf = Mathf.RoundToInt(Slider(new Rect(tauX + 22f, y + 8f, tauW - 22f, 18f), frameIdx, 0, nFrames - 1));
            if (nf != frameIdx) { frameIdx = nf; auto = false; LoadFrame(); }
        }
        GUI.Label(new Rect(tauX + tauW + 10f, y + 2f, 140f, 22f),
                  "τ = " + curTau + "   (" + (frameIdx + 1) + " / " + nFrames + ")", labelStyle);
        y += 34f;

        // 2 段目: 分布の帯（横軸 d、左が最大、右へ行くほど小さい）
        float barX = x0 + 150f, barW = fullW - 150f - 150f;
        GUI.Label(new Rect(x0, y + 1f, 150f, 22f), "値の大きさの分布", labelStyle);
        Rect bar = new Rect(barX, y, barW, 24f);
        GUI.DrawTexture(bar, histTex, ScaleMode.StretchToFill, false);
        Color old = GUI.color;
        GUI.color = new Color(1f, 0.85f, 0.1f, 1f);
        GUI.DrawTexture(new Rect(barX + barW * cutoffS - 1f, y - 2f, 2f, 28f), Texture2D.whiteTexture);
        GUI.color = old;
        y += 26f;
        // 目盛り
        float[] ticks = { 0f, 8f, 32f, 64f, 128f, 256f, 512f, 1024f, 2048f };
        foreach (float t in ticks)
        {
            float s = Mathf.Pow(t / AxisMaxBits, 1f / 3f);
            float tx = barX + barW * s - (t >= AxisMaxBits ? 34f : 2f);
            GUI.Label(new Rect(tx, y - 2f, 60f, 18f), t == 0f ? "最大" : "-" + t, smallStyle);
        }
        GUI.Label(new Rect(barX + barW + 10f, y - 26f, 140f, 22f), "マス " + curCount, labelStyle);
        GUI.Label(new Rect(x0, y - 4f, 150f, 20f), "最大から何ビット下か", smallStyle);
        y += 18f;

        // 3 段目: カットオフ
        GUI.Label(new Rect(x0, y, 150f, 22f), "カットオフ", labelStyle);
        float ns = Slider(new Rect(barX, y + 6f, barW, 18f), cutoffS, 0.02f, 1f);
        if (ns != cutoffS) { cutoffS = ns; CountShown(); }
        GUI.Label(new Rect(barX + barW + 10f, y, 150f, 22f), "-" + CutoffBits.ToString("F1") + "  表示 " + shownCount, labelStyle);
        y += 28f;

        // 4 段目: 球の大きさ
        GUI.Label(new Rect(x0, y, 150f, 22f), "球の大きさ", labelStyle);
        sizePct = Slider(new Rect(barX, y + 6f, barW, 18f), sizePct, 10f, 400f);
        GUI.Label(new Rect(barX + barW + 10f, y, 150f, 22f), sizePct.ToString("F0") + " %", labelStyle);
        y += 24f;
        string info = ix != null ? ix.desc : "";
        GUI.Label(new Rect(x0, y, fullW, 20f),
                  (loadError != "" ? loadError + "   " : "") + info, smallStyle);
        GUI.Label(new Rect(x0, 8f, W - 28f, 20f), "赤 = プラス、緑 = マイナス    ドラッグ: 回転 / ホイール: 拡大縮小 / 右ドラッグ: 移動", smallStyle);

        // カメラの操作（パネルの外）
        Event e = Event.current;
        if (!panel.Contains(e.mousePosition))
        {
            if (e.type == EventType.MouseDrag && e.button == 0)
            {
                yaw += e.delta.x * 0.4f;
                pitch = Mathf.Clamp(pitch + e.delta.y * 0.4f, -89f, 89f);
                e.Use();
            }
            else if (e.type == EventType.MouseDrag && (e.button == 1 || e.button == 2))
            {
                Quaternion rot = Quaternion.Euler(pitch, yaw, 0f);
                target += rot * new Vector3(-e.delta.x, e.delta.y, 0f) * (dist * 0.0011f);
                e.Use();
            }
            else if (e.type == EventType.ScrollWheel)
            {
                dist = Mathf.Clamp(dist * Mathf.Exp(e.delta.y * 0.03f), 0.05f, 20f);
                e.Use();
            }
        }
    }
}
