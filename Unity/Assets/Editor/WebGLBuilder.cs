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
";
        File.WriteAllText(htaccessPath, content);
        Debug.Log($"[WebGLBuilder] Wrote Apache .htaccess -> {htaccessPath}");
    }
}
