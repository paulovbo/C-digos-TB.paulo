## Bloco 1: Carregamento dos códigos

include("parameters_tb.jl")
include("functions_tb.jl")

## Bloco 2: Configuração do cenário

beta_cenario = 0.49

P0_data = calcular_P0(beta_cenario)
P1_data = calcular_P1(beta_cenario)
P2_data = calcular_P2(beta_cenario)

nomes_compartimentos = [:S, :Es, :Er, :Is, :Ir, :T, :R]

dfs_pontos = DataFrame[]

if !isnothing(P0_data)
    df_p0 = DataFrame([P0_data[1]], nomes_compartimentos)
    df_p0.q_val .= P0_data[2]
    df_p0.estability .= Int(P0_data[4])
    df_p0.ponto .= "P0"
    push!(dfs_pontos, df_p0)
end

if !isnothing(P1_data)
    df_p1 = DataFrame([P1_data[1]], nomes_compartimentos)
    df_p1.q_val .= P1_data[2]
    df_p1.estability .= Int(P1_data[4])
    df_p1.ponto .= "P1"
    push!(dfs_pontos, df_p1)
end

if !isnothing(P2_data)
    df_p2 = DataFrame([P2_data[1]], nomes_compartimentos)
    df_p2.q_val .= nothing  # P2 numérico não calcula sub-R0 direto na função
    df_p2.estability .= Int(P2_data[3])
    df_p2.ponto .= "P2"
    push!(dfs_pontos, df_p2)
end

df_cenario = vcat(dfs_pontos...)

df_cenario.beta .= beta_cenario
df_cenario.R0_sistema .= calcular_R0(beta_cenario)

cols_no_inicio = [:beta, :R0_sistema, :ponto, :q_val, :estability]
select!(df_cenario, cols_no_inicio, Not(cols_no_inicio))

XLSX.writetable("resultado_cenario_tb.xlsx", df_cenario, sheetname="Resultados", overwrite=true)

caminho_certo = joinpath(@__DIR__, "resultado_cenario_tb.xlsx")
XLSX.writetable(caminho_certo, df_cenario, sheetname="Resultados", overwrite=true)

println("Cenário salvo com sucesso em 'resultado_cenario_tb.xlsx'!")

## Bloco 3: Varredura Bidimensional

using ProgressMeter

beta_range = range(0.01, stop=1.5, length=100)
k_range    = range(0.1,  stop=10.0, length=100)

n_total = length(beta_range) * length(k_range)
barra_progresso = Progress(n_total, dt=0.5, desc="Varrendo Espaço de Parâmetros (β vs k)... ", color=:cyan)

colunas_tb = [
    :beta, :k, :Ponto, 
    :S, :Es, :Er, :Is, :Ir, :T, :R, 
    :R0_sistema, :Estavel, :Origem
]
df_varredura_2d = DataFrame([col => Any[] for col in colunas_tb])

function empurrar_dados_2d!(df, nome, b, k_val, res)
    if isnothing(res) return end
    
    if length(res) == 4  # P0 e P1
        ponto, q_val, _, est = res
        origem = "Analítico"
    else                # P2
        ponto, _, est = res
        q_val = calcular_R0(b) # Usa o R0 global para o P2
        origem = "Numérico"
    end
    
    S, Es, Er, Is, Ir, T, R = ponto
    push!(df, [b, k_val, nome, S, Es, Er, Is, Ir, T, R, q_val, est, origem])
end

for b in beta_range
    for kv in k_range
        
        res0 = calcular_P0(b)
        empurrar_dados_2d!(df_varredura_2d, "P0", b, kv, res0)
        
        res1 = calcular_P1(b)
        empurrar_dados_2d!(df_varredura_2d, "P1", b, kv, res1)
        
        res2 = calcular_P2(b)
        empurrar_dados_2d!(df_varredura_2d, "P2", b, kv, res2)
        
        # Avança a barra de carregamento animada
        next!(barra_progresso)
    end
end

println("\n Mapeamento concluído! Tamanho do DataFrame: ", nrow(df_varredura_2d))
display(first(df_varredura_2d, 10))

## Bloco 4: Plotagem do Mapa de Coexistência

using TidierPlots
using MacroTools # Garante o suporte para as macros do @chain/@filter se necessário

meu_tema_branco = Theme(
    backgroundcolor = :white,
    Axis = (
        backgroundcolor = :white,
        leftspinevisible = true,
        bottomspinevisible = true,
        leftspinecolor = :black,
        bottomspinecolor = :black,
        xticklabelsize = 16,
        yticklabelsize = 16,
        xlabelsize = 24,
        ylabelsize = 24
    )
)

df_grafico = DataFrame(
    beta = Float64.(df_varredura_2d.beta),
    k = Float64.(df_varredura_2d.k),
    Ponto = string.(df_varredura_2d.Ponto)
)

df_grafico.beta = round.(df_grafico.beta, digits=2)
df_grafico.k = round.(df_grafico.k, digits=2)

df_grafico_filtrado = filter(row -> row.Ponto in ["P0", "P1", "P2"], df_grafico)

df_resumo_grafico = combine(groupby(df_grafico_filtrado, [:beta, :k])) do sdf
    pontos_unicos = sort(unique(sdf.Ponto))
    return (Lista_Pontos = join(pontos_unicos, ", "),)
end

p1 = ggplot(df_resumo_grafico) +
    geom_point(
        aes(x = :beta, y = :k, color = :Lista_Pontos), 
        size = 3,         
        alpha = 1, 
        shape = :circle     
    ) +
    labs(
        x = L"\beta",          
        y = L"k",              
        color = "Equilíbrios"  
    ) +
    scale_color_manual(
        values = c(
            "#7F3C8D", "#11A579", "#3969AC", "#F2B701", 
            "#E73F74", "#80BA5A", "#E68310", "#008695"
        )
    ) + 
    meu_tema_branco;

display(p1)

ggsave("bifurcacao_tb_beta_k.eps", p1)

println("🎨 Gráfico gerado com sucesso e salvo como 'bifurcacao_tb_beta_k.eps'!")

## Bloco 5: Diagramas de Bifurcação em Painel

using Makie

meu_tema_branco2 = Theme(
    backgroundcolor = :white,
    Axis = (
        backgroundcolor = :white,
        leftspinevisible = true,
        bottomspinevisible = true,
        leftspinecolor = :black,
        bottomspinecolor = :black,
        xticklabelsize = 25,
        yticklabelsize = 25,
        xlabelsize = 50,
        ylabelsize = 50
    )
)

# Correção aqui: mapeado para .Estavel conforme criado no Bloco 3
df_fatia1 = DataFrame(
    k = Float64.(df_varredura_2d.k), beta = Float64.(df_varredura_2d.beta),
    Ponto = string.(df_varredura_2d.Ponto), Est = Bool.(df_varredura_2d.Estavel),
    Is = Float64.(df_varredura_2d.Is), Ir = Float64.(df_varredura_2d.Ir)
)
df_fatia1 = filter(row -> row.Ponto in ["P0", "P1", "P2"] && 0.2 <= row.beta <= 0.3, df_fatia1)
df_fatia1.Stability = [x == 1 ? "Stable" : "Unstable" for x in df_fatia1.Est]

p2 = ggplot(df_fatia1) +
    geom_point(aes(x = :k, y = :Is, color = :Stability), alpha = 0.8) +
    labs(x = L"k", y = L"I_s", title = "A") +
    scale_color_manual(values = c("#65179C", "#57D29D"), name = "Stability") + meu_tema_branco2

p5 = ggplot(df_fatia1) +
    geom_point(aes(x = :k, y = :Ir, color = :Stability), alpha = 0.8) +
    labs(x = L"k", y = L"I_r", title = "D") +
    scale_color_manual(values = c("#65179C", "#57D29D"), name = "Stability") + meu_tema_branco2


df_fatia2 = DataFrame(
    k = Float64.(df_varredura_2d.k), beta = Float64.(df_varredura_2d.beta),
    Ponto = string.(df_varredura_2d.Ponto), Est = Bool.(df_varredura_2d.Estavel),
    Is = Float64.(df_varredura_2d.Is), Ir = Float64.(df_varredura_2d.Ir)
)
df_fatia2 = filter(row -> row.Ponto in ["P0", "P1", "P2"] && 0.6 <= row.beta <= 0.7, df_fatia2)
df_fatia2.Stability = [x == 1 ? "Stable" : "Unstable" for x in df_fatia2.Est]

p3 = ggplot(df_fatia2) +
    geom_point(aes(x = :k, y = :Is, color = :Stability), alpha = 0.8) +
    labs(x = L"k", y = L"I_s", title = "B") +
    scale_color_manual(values = c("#65179C", "#57D29D"), name = "Stability") + meu_tema_branco2

p6 = ggplot(df_fatia2) +
    geom_point(aes(x = :k, y = :Ir, color = :Stability), alpha = 0.8) +
    labs(x = L"k", y = L"I_r", title = "E") +
    scale_color_manual(values = c("#65179C", "#57D29D"), name = "Stability") + meu_tema_branco2


df_fatia3 = DataFrame(
    k = Float64.(df_varredura_2d.k), beta = Float64.(df_varredura_2d.beta),
    Ponto = string.(df_varredura_2d.Ponto), Est = Bool.(df_varredura_2d.Estavel),
    Is = Float64.(df_varredura_2d.Is), Ir = Float64.(df_varredura_2d.Ir)
)
df_fatia3 = filter(row -> row.Ponto in ["P0", "P1", "P2"] && 1.1 <= row.beta <= 1.2, df_fatia3)
df_fatia3.Stability = [x == 1 ? "Stable" : "Unstable" for x in df_fatia3.Est]

p4 = ggplot(df_fatia3) +
    geom_point(aes(x = :k, y = :Is, color = :Stability), alpha = 0.8) +
    labs(x = L"k", y = L"I_s", title = "C") +
    scale_color_manual(values = c("#65179C", "#57D29D"), name = "Stability") + meu_tema_branco2

p7 = ggplot(df_fatia3) +
    geom_point(aes(x = :k, y = :Ir, color = :Stability), alpha = 0.8) +
    labs(x = L"k", y = L"I_r", title = "F") +
    scale_color_manual(values = c("#65179C", "#57D29D"), name = "Stability") + meu_tema_branco2


# --- MONTAGEM E POLIMENTO DO LAYOUT COM MAKIE NATIVO ---
layout_spec = (p2 + p3 + p4) / (p5 + p6 + p7)
fig = draw_ggplot(layout_spec).figure

legendas_para_remover = [c for c in fig.content if c isa Makie.Legend]
for leg in legendas_para_remover
    delete!(leg)
end
trim!(fig.layout)

elem_stable   = MarkerElement(color = "#65179C", marker = :circle, markersize = 15)
elem_unstable = MarkerElement(color = "#57D29D", marker = :circle, markersize = 15)

Legend(
    fig[3, 1:3], 
    [elem_stable, elem_unstable],    
    ["Stable", "Unstable"],       
    "Stability",               
    orientation = :horizontal, 
    titleposition = :left,
    halign = :center, labelsize = 20, titlesize = 25
)

resize!(fig, 950, 900)
rowsize!(fig.layout, 2, Auto())

eixos = [c for c in fig.content if c isa Axis]
for (i, ax) in enumerate(eixos)
    linha = div(i-1, 3) + 1
    coluna = mod(i-1, 3) + 1
    fig[linha, coluna] = ax

    ax.aspect = nothing 
    ax.halign = :center 
    ax.valign = :center
    ax.xautolimitmargin = (0.01, 0.0) 
    ax.xlabelsize = 30      
    ax.ylabelsize = 30      
    ax.xticklabelsize = 20  
    ax.yticklabelsize = 20 
    ax.titlesize = 30  
end

colgap!(fig.layout, 20)

display(fig)
save("bifurcacao_fatias_tb.pdf", fig)

println("💾 Painel de bifurcação salvo com sucesso como 'bifurcacao_fatias_tb.pdf'!")