

#include("parameters_tb.jl")
include("functions_tb.jl")


## ------------------------------


R0r_v = collect(0.1:0.1:4.0)
R0s_v  = collect(0.1:0.1:4.0)


β_v = R0s_v ./ (((Λ / μ) * (γ + μ) * (δ + p * μ)) / ((δ + μ) * ((μ + k + d_S) * (γ + μ) - σ * γ * k)))
#R0s.(β_v, 0.1)

#R0r(β, ϕ) = (ϕ * β * (Λ / μ) * (p * μ + δ)) / ((δ + μ) * (η + μ + d_R))


df_beta = DataFrame([col => Any[] for col in [:beta, :R0s, :R0r, :phi]])


for (R0r_i, β) in Iterators.product(R0s_v, β_v)
    R0s_i = R0s(β, 0.0)
    ϕ = R0r_i/((β * (Λ / μ) * (p * μ + δ)) / ((δ + μ) * (η + μ + d_R)))
    # Adiciona a linha respeitando a ordem das colunas do DataFrame 
    push!(df_beta, [β, R0s_i, R0r_i, ϕ])
end

colunas = [
    :beta, :phi, :ponto, 
    :S, :Es, :Er, :Is, :Ir, :T, :R, 
    :R0s, :R0r, :estabilidade
]

df_equilibrios = DataFrame([col => Any[] for col in colunas])


@showprogress "Calculando equilíbrios..." for i in eachindex(df_beta.beta)

        β = df_beta.beta[i]
        ϕ = df_beta.phi[i]

        # Cálculo dos pontos de equilíbrio do modelo
        p0_res = calcular_P0(β, ϕ)
        adicionar_resultado!(df_equilibrios, "P0", β, ϕ, p0_res)

        p1_res = calcular_P1(β, ϕ)
        adicionar_resultado!(df_equilibrios, "P1", β, ϕ, p1_res)

        p2_res = calcular_P2(β, ϕ)
        adicionar_resultado!(df_equilibrios, "P2", β, ϕ, p2_res)

end


#CSV.write("df_equilibrios.csv", df_equilibrios)

# 1. Cria um tema customizado com tudo o que você pediu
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
        xlabelsize = 30,
        ylabelsize = 30
    )
)

# 1. Garanta que os dados estão limpos e são do tipo correto (fora do Tidier)
df_limpo = DataFrame(
    beta = Float64.(df_equilibrios.beta),
    phi = Float64.(df_equilibrios.phi),
    R0r = Float64.(df_equilibrios.R0r),
    R0s = Float64.(df_equilibrios.R0s),
    Ponto = string.(df_equilibrios.ponto)
)

# 2. Arredondamento explícito
df_limpo.R0r = round.(df_limpo.R0r, digits=2)
df_limpo.R0s = round.(df_limpo.R0s, digits=2)

df_limpo = df_limpo[df_limpo.R0r .<= 4.0, :]

# 3. Agrupamento usando a sintaxe nativa do DataFrames (mais robusta para Any/Float)
df_resumo = combine(groupby(df_limpo, [:R0r, :R0s])) do sdf
    # Aqui dentro, 'sdf' é o sub-dataframe de cada grupo
    pontos_unicos = sort(unique(sdf.Ponto))
    return (Lista_Pontos = join(pontos_unicos, ", "),)
end

p1 = ggplot(df_resumo) +
    geom_point(
        aes(x = :R0r, y = :R0s, color = :Lista_Pontos), 
        size = 8,         # Equivalente ao markersize
        alpha = 1, shape = :circle         # Transparência
    ) +
    labs(
        x = L"R_{0r}",
        y = L"R_{0s}",
        color = "Points"    # Título da legenda (ajuste como preferir)
    ) +
    #geom_vline(xintercept = 1, color = :black, linestyle = :dash)+
    #geom_hline(yintercept = 1, color = :black, linestyle = :dot)+
    scale_color_manual(
    values = c(
        "#7F3C8D", "#11A579", "#3969AC", "#F2B701", 
        "#E73F74", "#80BA5A", "#E68310", "#008695", 
        "#CF1C90", "#f97b72", "#4b4b8f", "#A5AA99"
    )
    )+ # Mantém a paleta de cores 'tab10'
    meu_tema_branco;
p1

# 2. Use a função save do Makie para exportar
ggsave("est_C1.png", p1) # Salva em formato vetorial PDF (ótimo para artigos)

##---------------------------------------------------------

betas = collect(0.1:0.1:30)
phis = collect(0.1:0.1:2)


df_equilibrios = DataFrame([col => Any[] for col in colunas])


@showprogress "Calculando equilíbrios..." for (β, ϕ) in Iterators.product(betas, phis)
        # Cálculo dos pontos de equilíbrio do modelo
        p0_res = calcular_P0(β, ϕ)
        adicionar_resultado!(df_equilibrios, "P0", β, ϕ, p0_res)

        p1_res = calcular_P1(β, ϕ)
        adicionar_resultado!(df_equilibrios, "P1", β, ϕ, p1_res)

        p2_res = calcular_P2(β, ϕ)
        adicionar_resultado!(df_equilibrios, "P2", β, ϕ, p2_res)

end

# 1. Garanta que os dados estão limpos e são do tipo correto (fora do Tidier)
df_limpo = DataFrame(
    beta = Float64.(df_equilibrios.beta),
    phi = Float64.(df_equilibrios.phi),
    R0r = Float64.(df_equilibrios.R0r),
    R0s = Float64.(df_equilibrios.R0s),
    Ponto = string.(df_equilibrios.ponto)
)

df_limpo[df_limpo.Ponto .== "P2", :]
# 2. Arredondamento explícito
df_limpo.R0r = round.(df_limpo.R0r, digits=2)
df_limpo.R0s = round.(df_limpo.R0s, digits=2)


# 3. Agrupamento usando a sintaxe nativa do DataFrames (mais robusta para Any/Float)
df_resumo = combine(groupby(df_limpo, [:beta, :phi])) do sdf
    # Aqui dentro, 'sdf' é o sub-dataframe de cada grupo
    pontos_unicos = sort(unique(sdf.Ponto))
    return (Lista_Pontos = join(pontos_unicos, ", "),)
end

p1 = ggplot(df_resumo) +
    geom_point(
        aes(x = :beta, y = :phi, color = :Lista_Pontos), 
        size = 8,         # Equivalente ao markersize
        alpha = 1, shape = :circle         # Transparência
    ) +
    labs(
        x = L"\beta",
        y = L"\phi",
        color = "Points"    # Título da legenda (ajuste como preferir)
    ) +
    #geom_vline(xintercept = 1, color = :black, linestyle = :dash)+
    #geom_hline(yintercept = 1, color = :black, linestyle = :dot)+
    scale_color_manual(
    values = c(
        "#7F3C8D", "#11A579", "#3969AC", "#F2B701", 
        "#E73F74", "#80BA5A", "#E68310", "#008695", 
        "#CF1C90", "#f97b72", "#4b4b8f", "#A5AA99"
    )
    )+ # Mantém a paleta de cores 'tab10'
    meu_tema_branco;
p1

# 2. Use a função save do Makie para exportar
ggsave("est_C2.png", p1) # Salva em formato vetorial PDF (ótimo para artigos)

