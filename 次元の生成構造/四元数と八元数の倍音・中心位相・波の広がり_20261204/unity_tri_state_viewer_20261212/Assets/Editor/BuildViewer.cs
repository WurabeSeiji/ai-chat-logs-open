// コマンドラインからのビルド用（2026-12-12）。
//   Unity -batchmode -quit -projectPath <このフォルダ> -executeMethod BuildViewer.Build
using UnityEditor;
using UnityEditor.SceneManagement;
using UnityEngine;

public static class BuildViewer
{
    const string ScenePath = "Assets/Scenes/Main.unity";

    public static void MakeScene()
    {
        var scene = EditorSceneManager.NewScene(NewSceneSetup.EmptyScene, NewSceneMode.Single);
        var camGo = new GameObject("Main Camera");
        camGo.tag = "MainCamera";
        camGo.AddComponent<Camera>();
        var go = new GameObject("TriStateViewer");
        go.AddComponent<TriStateViewer>();
        EditorSceneManager.SaveScene(scene, ScenePath);
        EditorBuildSettings.scenes = new[] { new EditorBuildSettingsScene(ScenePath, true) };
    }

    public static void Build()
    {
        MakeScene();
        PlayerSettings.productName = "TriStateViewer";
        PlayerSettings.companyName = "tri";
        PlayerSettings.fullScreenMode = FullScreenMode.Windowed;
        PlayerSettings.defaultScreenWidth = 1600;
        PlayerSettings.defaultScreenHeight = 1000;
        PlayerSettings.resizableWindow = true;
        PlayerSettings.runInBackground = true;
        var opts = new BuildPlayerOptions
        {
            scenes = new[] { ScenePath },
            locationPathName = "Builds/TriStateViewer.app",
            target = BuildTarget.StandaloneOSX,
            options = BuildOptions.None,
        };
        var report = BuildPipeline.BuildPlayer(opts);
        Debug.Log("BUILD_RESULT " + report.summary.result + " errors=" + report.summary.totalErrors + " size=" + report.summary.totalSize);
        if (report.summary.result != UnityEditor.Build.Reporting.BuildResult.Succeeded) EditorApplication.Exit(1);
    }
}
