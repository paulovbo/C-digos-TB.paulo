

#include("parameters_tb.jl")
include("functions_tb.jl")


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


#include("parameters_tb.jl")
include("functions_tb.jl")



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


colunas = [
    :beta, :phi, :ponto, 
    :S, :Es, :Er, :Is, :Ir, :T, :R, 
    :R0s, :R0r, :estabilidade
]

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
    Ponto = string.(df_equilibrios.ponto),
    Estabilidade = string.(df_equilibrios.estabilidade),
    Ir = Float64.(df_equilibrios.Ir),
    Is = Float64.(df_equilibrios.Is)
)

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
    geom_vline(xintercept = 4.0, color = :black, linestyle = :dash)+
    labs(
        x = L"\beta",
        y = L"\phi"
        #,
        #color = "Points"    # Título da legenda (ajuste como preferir)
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

# 2. Use a função save do Makie para exportar
ggsave("est_C2.png", p1) # Salva em formato vetorial PDF (ótimo para artigos)



df_check = @chain df_limpo begin
    @filter(beta == 4.0)
end

@chain df_check begin
    @filter(beta == 4.0, phi == 0.8, Estabilidade == "true")
end

mapa_pontos = Dict(
    "P0" => :circle,
    "P1" => :rect,
    "P2" => :utriangle,
    "P3" => :diamond,
    "P4" => :cross,
    "P5" => :xcross,
    "P6" => :star5
    # Adicione os demais pontos presentes no seu dataset aqui
)


# 2. Crie a nova coluna no DataFrame
df_check.Ponto_shape = [get(mapa_pontos, p, :circle) for p in df_check.Ponto]

# 3. Plote utilizando a nova coluna no aes(shape = ...)
p2 = ggplot(df_check) +
    geom_point(
        aes(x = :phi, y = :Ir, color = :Estabilidade), 
        size = 8,         # Equivalente ao markersize
        alpha = 1, shape = :circle         # Transparência
    ) +
    labs(
        x = L"\phi",
        y = L"Ir",
        color = "Estabilidade"    # Título da legenda (ajuste como preferir)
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


p3 = ggplot(df_check) +
    geom_point(
        aes(x = :phi, y = :Is, color = :Estabilidade), 
        size = 8,         # Equivalente ao markersize
        alpha = 1, shape = :circle         # Transparência
    ) +
    labs(
        x = L"\phi",
        y = L"Is",
        color = "Estabilidade"    # Título da legenda (ajuste como preferir)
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

# 1. Monte o layout juntando seus gráficos
layout_spec = (p1/p2)/p3




# Runge-Kutta

# β = 4.0 e ϕ = 0.2

 function modelo_tuberculose!(du, u, p, t)
    # 1. Desempacotar variáveis de estado (10 variáveis)
   # Estados
    S, E_s, E_r, I_s, I_r, T, R = u

    β = p[1]
    ϕ = p[2]
    # Equações
    du[1] = Λ - β * S * (I_s + ϕ * I_r) - μ * S
    du[2] = (1 - p_par) * β * S * I_s - (δ + μ + x * β * I_s) * E_s
    du[3] = (1 - p_par) * ϕ * β * S * I_r - (δ + μ + x * ϕ * β * I_r) * E_r
    du[4] = p_par * β * S * I_s + δ * E_s + x * β * E_s * I_s + σ * γ * T + y * β * R * I_s - (k + μ + d_S) * I_s
    du[5] = p_par * ϕ * β * S * I_r + δ * E_r + x * ϕ * β * E_r * I_r + α * γ * T + y * ϕ * β * R * I_r - (η + μ + d_R) * I_r
    du[6] = k * I_s - (γ + μ) * T
    du[7] = (1 - α - σ) * γ * T + η * I_r - (y * β * I_s + y * ϕ * β * I_r + μ) * R
end

#? Um gráfico com o ponto que ninguem é estável
# condiçoes iniciais
u0 = [1000, 0, 0, 1, 1, 0, 0, 0]
β = 4.0
ϕ = 0.8 # 0.4?


p = (β, ϕ)
tspan = (0.0, 1000.0)

prob = ODEProblem(modelo_tuberculose!, u0, tspan, p)

# Resolve a EDO de forma silenciosa para não poluir o terminal em paralelo (save_everystep=false economiza muita memória)
sol = DifferentialEquations.solve(prob, Rosenbrock23())

# 5. Plotar os resultados básicos
Plots.plot(sol, idxs=(4:5), label=["Is" "Ir"], title="Número de infectados")

sol.u[end]

#? Um gráfico com o ponto P1 estável


df_limpo[df_limpo.Ponto .== "P1" .&& df_limpo.Estabilidade .== "true",:]
df_limpo[df_limpo.Ponto .== "P1" .&& df_limpo.Estabilidade .== "true", [:Is, :Ir]]

# condiçoes iniciais
u0 = [1000, 0, 0, 1, 1, 0, 0]
β = 2.9 #coexistencia
ϕ = 0.6 # 0.4?


p = (β, ϕ)
tspan = (0.0, 100000000.0)

prob = ODEProblem(modelo_tuberculose!, u0, tspan, p)

# Resolve a EDO de forma silenciosa para não poluir o terminal em paralelo (save_everystep=false economiza muita memória)
sol = DifferentialEquations.solve(prob, Rosenbrock23())



# 5. Plotar os resultados básicos
#Plots.plot(sol, idxs=(1:4), label=["A" "Aw" "I" "Iw"], title="População de Mosquitos")
Plots.plot(sol, idxs=(4:5), label=["Is" "Ir"], yscale = :log10, title="Número de infectados")

sol.u[end]





#? Um gráfico com o ponto P2 estável


df_limpo[df_limpo.Ponto .== "P2" .&& df_limpo.Estabilidade .== "true",:]
df_limpo[df_limpo.Ponto .== "P2" .&& df_limpo.Estabilidade .== "true", [:Is, :Ir]]

u0 = [1000, 0, 0, 1, 1, 0, 0]
β = 2.1 #coexistencia
ϕ = 0.5 # 0.4?


p = (β, ϕ)
tspan = (0.0, 10000000.0)

prob = ODEProblem(modelo_tuberculose!, u0, tspan, p)

# Resolve a EDO de forma silenciosa para não poluir o terminal em paralelo (save_everystep=false economiza muita memória)
sol = DifferentialEquations.solve(prob, Rosenbrock23())



# 5. Plotar os resultados básicos
#Plots.plot(sol, idxs=(1:4), label=["A" "Aw" "I" "Iw"], title="População de Mosquitos")
Plots.plot(sol, idxs=(4:5), label=["Is" "Ir"], yscale = :log10, title="Número de infectados")

sol.u[end]



df_limpo[df_limpo.Ponto .== "P1" .&& df_limpo.Estabilidade .== "true", [:Is, :Ir]]

##simulacao individual
# 1. Condições Iniciais (u0) - Altere para os valores reais do seu problema
# Ordem: A, Aw, I, Iw, F, Fw, M, Mw, MT, U
u0 = [500.0, 100.0, 50.0, 10.0, 40.0, 10.0, 60.0, 15.0, 10.0, 0.0]

# 2. Definição dos Parâmetros (p) como NamedTuple
# Substitua os valores fictícios abaixo pelos dados reais da sua pesquisa
p = (
   0.4, 0.35, 0.1, 0.4, 0.35, 0.05, 0.0           # Vetor com os 6 coeficientes para o cálculo de Λ
)

# 3. Tempo de simulação (Início, Fim)
tspan = (0.0, 15000.0)

# 4. Configurar e resolver o problema de EDO
prob = ODEProblem(modelo_mosquito!, u0, tspan, p)
sol = solve(prob, Tsit5(), reltol=1e-6, abstol=1e-6)
