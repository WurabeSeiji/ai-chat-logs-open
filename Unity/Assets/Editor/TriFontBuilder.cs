// TriStateAnimationModule が使う文字だけを入れた TMP のフォント（静的）を作る（2026-12-12）。
//   Unity -batchmode -quit -projectPath <Unity> -executeMethod TriFontBuilder.Build
// 元のフォントは Noto Sans CJK JP（SIL Open Font License）。既存の JapaneseSDF（360 文字）に無い文字を補うため、
// AnimationTabHost がこのフォントをフォールバックとして登録する。
using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using TMPro;
using UnityEditor;
using UnityEngine;
using UnityEngine.TextCore.LowLevel;

public static class TriFontBuilder
{
    const string OutPath = "Assets/Resources/Fonts/TriViewerSDF.asset";

    public static void Build()
    {
        string src = Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.UserProfile), "Library/Fonts/NotoSansCJKjp-Regular.otf");
        if (!File.Exists(src)) { Debug.LogError("TRI_FONT source font not found: " + src); EditorApplication.Exit(1); return; }

        var set = new SortedSet<char>();
        for (int c = 0x20; c <= 0x7e; c++) set.Add((char)c);
        foreach (string f in new[] { "Assets/Scripts/TriStateAnimationModule.cs", "Assets/Scripts/TriStateTriangleNormalizedModule.cs" })
            foreach (char ch in File.ReadAllText(f)) if (ch > 0x7f && !char.IsControl(ch)) set.Add(ch);
        string chars = new string(set.ToArray());

        var fa = TMP_FontAsset.CreateFontAsset(src, 0, 40, 5, GlyphRenderMode.SDFAA, 1024, 1024);
        if (fa == null) { Debug.LogError("TRI_FONT CreateFontAsset failed"); EditorApplication.Exit(1); return; }
        string missing;
        fa.TryAddCharacters(chars, out missing);
        fa.atlasPopulationMode = AtlasPopulationMode.Static;

        AssetDatabase.DeleteAsset(OutPath);
        AssetDatabase.CreateAsset(fa, OutPath);
        fa.material.name = "TriViewerSDF Material";
        AssetDatabase.AddObjectToAsset(fa.material, fa);
        foreach (var t in fa.atlasTextures)
        {
            t.name = "TriViewerSDF Atlas";
            AssetDatabase.AddObjectToAsset(t, fa);
        }
        // 元のフォントの場所（このマシンのホームのパス）を資産に残さない
        var so = new SerializedObject(fa);
        var sp = so.FindProperty("m_SourceFontFilePath");
        if (sp != null) { sp.stringValue = ""; so.ApplyModifiedPropertiesWithoutUndo(); }
        EditorUtility.SetDirty(fa);
        AssetDatabase.SaveAssets();
        Debug.Log("TRI_FONT chars=" + chars.Length + " missing=[" + missing + "]");
    }
}
