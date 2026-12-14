using System;
using System.IO;
using System.Linq;
using UnityEditor;
using UnityEditor.Build.Reporting;
using UnityEngine;

public static class WebGLBuilder
{
    private const string OutputPath = "Builds/WebGL";

    [MenuItem("Build/Build WebGL (WASM)")]
    public static void BuildWebGL()
    {
        // PC・スマホの静的ホスティング（Apache / GitHub Pages / python http.server 等）で確実に起動する設定
        PlayerSettings.WebGL.compressionFormat = WebGLCompressionFormat.Gzip;
        PlayerSettings.WebGL.decompressionFallback = true;
        PlayerSettings.WebGL.threadsSupport = false;
        PlayerSettings.runInBackground = true;

        string[] scenes = EditorBuildSettings.scenes
            .Where(s => s.enabled)
            .Select(s => s.path)
            .ToArray();

        if (scenes.Length == 0)
        {
            scenes = new[] { "Assets/Scenes/SampleScene.unity" };
        }

        // 関数番号と名前の対応表（symbols.json）を付けて出す。ブラウザのエラー表示に関数名が出るようになる
        // （iPhone の Safari で出た RangeError の場所を特定するため、2026-12-12）。TRI_WEBGL_SYMBOLS=0 で付けない
        bool withSymbols = Environment.GetEnvironmentVariable("TRI_WEBGL_SYMBOLS") != "0";
        string outputPath = OutputPath;
        var prevSymbolMode = PlayerSettings.WebGL.debugSymbolMode;
        PlayerSettings.WebGL.debugSymbolMode = withSymbols ? WebGLDebugSymbolMode.External : WebGLDebugSymbolMode.Off;

        var options = new BuildPlayerOptions
        {
            scenes = scenes,
            locationPathName = outputPath,
            target = BuildTarget.WebGL,
            options = BuildOptions.None
        };

        BuildReport report = BuildPipeline.BuildPlayer(options);
        BuildSummary summary = report.summary;
        PlayerSettings.WebGL.debugSymbolMode = prevSymbolMode;

        if (summary.result == BuildResult.Succeeded)
        {
            WriteApacheHtaccess(outputPath);
            if (withSymbols) InstallErrorReport(outputPath);
            AddBuildIdToUrls(outputPath);
            Debug.Log($"[WebGLBuilder] Build succeeded: {summary.totalSize} bytes -> {outputPath}");
            if (Application.isBatchMode)
            {
                EditorApplication.Exit(0);
            }
        }
        else
        {
            Debug.LogError($"[WebGLBuilder] Build failed: {summary.result} (errors: {summary.totalErrors})");
            if (Application.isBatchMode)
            {
                EditorApplication.Exit(1);
            }
        }
    }

    // 診断用：エラーの全文と関数名をページ上に出すスクリプトを index.html に差し込み、
    // 関数番号と名前の対応表を、圧縮なし・名前を 100 文字までに切った形で Build/ に置く
    private static void InstallErrorReport(string outputDir)
    {
        string name = Path.GetFileName(outputDir);
        string symGz = Path.Combine(outputDir, "Build", name + ".symbols.json.unityweb");
        string symOut = Path.Combine(outputDir, "Build", name + ".symbols.small.json");
        if (File.Exists(symGz))
        {
            string json;
            using (var fs = File.OpenRead(symGz))
            using (var gz = new System.IO.Compression.GZipStream(fs, System.IO.Compression.CompressionMode.Decompress))
            using (var rd = new StreamReader(gz))
            {
                json = rd.ReadToEnd();
            }
            // "番号":"名前" の名前だけを 100 文字に切る
            json = System.Text.RegularExpressions.Regex.Replace(json, "\"((?:[^\"\\\\]|\\\\.){100})(?:[^\"\\\\]|\\\\.)*\"", "\"$1\"");
            File.WriteAllText(symOut, json);
        }
        else
        {
            Debug.LogWarning($"[WebGLBuilder] symbols not found: {symGz}");
        }

        string indexPath = Path.Combine(outputDir, "index.html");
        string html = File.ReadAllText(indexPath);
        string js = File.ReadAllText("Assets/Editor/WebGLDiag/error_report.js.txt").Replace("WebGL.symbols.small.json", name + ".symbols.small.json");
        int at = html.IndexOf("<body", StringComparison.Ordinal);
        int close = at >= 0 ? html.IndexOf('>', at) : -1;
        if (close < 0)
        {
            Debug.LogWarning("[WebGLBuilder] <body> not found in index.html");
            return;
        }
        html = html.Substring(0, close + 1) + "\n    <script>\n" + js + "    </script>" + html.Substring(close + 1);
        File.WriteAllText(indexPath, html);
        Debug.Log($"[WebGLBuilder] Installed error report -> {indexPath}");
    }

    // 2026-12-14：ブラウザが古いファイルを使い続けないようにする（木原さんの指摘）。
    // 新しい版を公開したあと、ブラウザに残った古い wasm と新しい framework.js が組み合わさって
    // 起動時に「function signature mismatch」になることがあった。
    // index.html が読む Build/ のファイルの URL に、ビルドした時刻（ビルド番号）を ?v= で付ける。
    // ビルドし直すと URL が変わるので、必ずサーバから取り直す。同じ版のあいだはブラウザの保存分が使える。
    // index.html 自身は .htaccess の Cache-Control: no-cache で毎回サーバに確かめさせる（WriteApacheHtaccess）。
    // 状態のデータ（StreamingAssets）は表示スクリプトの側で扱う（TriStateAnimationModule.cs の Url と FrameUrl）。
    private static void AddBuildIdToUrls(string outputDir)
    {
        string id = DateTime.Now.ToString("yyyyMMddHHmmss");
        string indexPath = Path.Combine(outputDir, "index.html");
        string html = File.ReadAllText(indexPath);
        int n = 0;
        foreach (string ext in new[] { ".loader.js", ".data.unityweb", ".framework.js.unityweb", ".wasm.unityweb",
                                       ".symbols.json.unityweb", ".symbols.small.json" })
        {
            string from = ext + "\"";
            string to = ext + "?v=" + id + "\"";
            int c = html.Split(new[] { from }, StringSplitOptions.None).Length - 1;
            if (c > 0) { html = html.Replace(from, to); n += c; }
        }
        File.WriteAllText(indexPath, html);
        File.WriteAllText(Path.Combine(outputDir, "build_id.txt"), id + "\n");
        Debug.Log($"[WebGLBuilder] Build id {id}: added to {n} urls in {indexPath}");
    }

    private static void WriteApacheHtaccess(string outputDir)
    {
        string htaccessPath = Path.Combine(outputDir, ".htaccess");
        const string content =
@"<IfModule mod_mime.c>
  AddType application/wasm .wasm
  AddType application/javascript .js
  AddType application/octet-stream .unityweb
</IfModule>

<IfModule mod_dir.c>
  DirectorySlash On
</IfModule>

# 2026-12-14: always ask the server whether a file has changed before using a stored copy
# (unchanged files are answered with 304 and are not sent again).
<IfModule mod_headers.c>
  Header set Cache-Control ""no-cache""
</IfModule>
";
        File.WriteAllText(htaccessPath, content);
        Debug.Log($"[WebGLBuilder] Wrote Apache .htaccess -> {htaccessPath}");
    }
}
