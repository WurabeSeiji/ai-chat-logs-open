// 1 マスを 1 個の球（カメラを向く四角に円を描いたもの）として描く。URP 用。
// uv  : xy = 四角の角（-1..1）、z = 符号（+1 / -1）
// uv2 : d（その歩の最大から何ビット下か）
// 2026-12-17：頂点を詰めた形式にしたので、符号を uv の z に移した（TriStateAnimationModule の BuildMesh と対）。
// 半径 = _Radius * (1 - d / _Cutoff)。d > _Cutoff のマスは描かない。赤がプラス、緑がマイナス。
Shader "Custom/TriPointSphereURP"
{
    Properties
    {
        _Cutoff ("Cutoff (bits)", Float) = 32
        _Radius ("Radius", Float) = 0.01
    }
    SubShader
    {
        Tags { "RenderPipeline" = "UniversalPipeline" "RenderType" = "Opaque" "Queue" = "Geometry" }
        Cull Off
        ZWrite On

        Pass
        {
            HLSLPROGRAM
            #pragma vertex vert
            #pragma fragment frag
            #include "Packages/com.unity.render-pipelines.universal/ShaderLibrary/Core.hlsl"

            struct Attributes
            {
                float4 positionOS : POSITION;
                float4 uv : TEXCOORD0;
                float uv2 : TEXCOORD1;
            };

            struct Varyings
            {
                float4 positionHCS : SV_POSITION;
                float2 uv : TEXCOORD0;
                float3 col : TEXCOORD1;
            };

            CBUFFER_START(UnityPerMaterial)
                float _Cutoff;
                float _Radius;
            CBUFFER_END

            Varyings vert(Attributes IN)
            {
                Varyings OUT;
                float d = IN.uv2;
                float t = saturate(1.0 - d / max(_Cutoff, 1e-6));
                float r = (d <= _Cutoff) ? _Radius * t : 0.0;
                float3 vp = TransformWorldToView(TransformObjectToWorld(IN.positionOS.xyz));
                vp.xy += IN.uv.xy * r;
                OUT.positionHCS = TransformWViewToHClip(vp);
                OUT.uv = IN.uv.xy;
                OUT.col = (IN.uv.z >= 0.0) ? float3(1.0, 0.05, 0.03) : float3(0.03, 1.0, 0.06);
                return OUT;
            }

            half4 frag(Varyings IN) : SV_Target
            {
                float r2 = dot(IN.uv, IN.uv);
                clip(1.0 - r2);
                float nz = sqrt(1.0 - r2);
                float shade = 0.12 + 0.88 * nz * nz;
                return half4(IN.col * shade, 1.0);
            }
            ENDHLSL
        }
    }
}
