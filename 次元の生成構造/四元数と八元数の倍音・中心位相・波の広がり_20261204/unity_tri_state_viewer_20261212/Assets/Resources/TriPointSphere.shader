// 1 マスを 1 個の球（カメラを向く四角に円を描いたもの）として描く。
// uv  : 四角の角（-1..1）
// uv2 : x = d（その歩の最大から何ビット下か）、y = 符号（+1 / -1）
// 半径 = _Radius * (1 - d / _Cutoff)。d > _Cutoff のマスは描かない。赤がプラス、緑がマイナス。
Shader "Tri/PointSphere"
{
    SubShader
    {
        Tags { "RenderType" = "Opaque" "Queue" = "Geometry" }
        Pass
        {
            Cull Off
            ZWrite On
            CGPROGRAM
            #pragma vertex vert
            #pragma fragment frag
            #include "UnityCG.cginc"

            float _Cutoff;
            float _Radius;

            struct appdata
            {
                float4 vertex : POSITION;
                float2 uv : TEXCOORD0;
                float2 uv2 : TEXCOORD1;
            };

            struct v2f
            {
                float4 pos : SV_POSITION;
                float2 uv : TEXCOORD0;
                float3 col : COLOR0;
            };

            v2f vert(appdata v)
            {
                v2f o;
                float d = v.uv2.x;
                float t = saturate(1.0 - d / max(_Cutoff, 1e-6));
                float r = (d <= _Cutoff) ? _Radius * t : 0.0;
                float3 vp = UnityObjectToViewPos(v.vertex.xyz);
                vp.xy += v.uv * r;
                o.pos = mul(UNITY_MATRIX_P, float4(vp, 1.0));
                o.uv = v.uv;
                float3 plus = float3(1.0, 0.12, 0.08);
                float3 minus = float3(0.08, 1.0, 0.15);
                o.col = (v.uv2.y >= 0.0) ? plus : minus;
                return o;
            }

            fixed4 frag(v2f i) : SV_Target
            {
                float r2 = dot(i.uv, i.uv);
                clip(1.0 - r2);
                float nz = sqrt(1.0 - r2);
                float shade = 0.30 + 0.70 * nz;
                return fixed4(i.col * shade, 1.0);
            }
            ENDCG
        }
    }
}
