include("parameters_tb.jl")
include("functions_tb.jl")


# 1. Cria um tema customizado atualizado (sem grade e sem borda na legenda)
meu_tema_branco = Theme(
    backgroundcolor = :white,
    Axis = (
        backgroundcolor = :white,
        leftspinevisible = true,
        bottomspinevisible = true,
        leftspinecolor = :black,
        bottomspinecolor = :black,
        xgridvisible = false, # Remove grade vertical
        ygridvisible = false, # Remove grade horizontal
        xticklabelsize = 16,
        yticklabelsize = 16,
        xlabelsize = 30,
        ylabelsize = 30
    ),
    Legend = (
        framevisible = false, # Remove a borda da legenda
        labelsize = 16
    )
)


## ------------------------------


R0r_v = collect(0.1:0.1:4.0)
R0s_v  = collect(0.1:0.1:4.0)


β_v = R0s_v ./ (((Λ / μ) * (γ + μ) * (δ + p_par * μ)) / ((δ + μ) * ((μ + k + d_S) * (γ + μ) - σ * γ * k)))

df_beta = DataFrame([col => Any[] for col in [:beta, :R0s, :R0r, :phi]])


for (R0r_i, β) in Iterators.product(R0s_v, β_v)
    R0s_i = R0s(β, 0.0)
    ϕ = R0r_i/((β * (Λ / μ) * (p_par * μ + δ)) / ((δ + μ) * (η + μ + d_R)))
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

# 2. Arredondamento explícito
df_limpo.R0r = round.(df_limpo.R0r, digits=2)
df_limpo.R0s = round.(df_limpo.R0s, digits=2)

df_limpo = df_limpo[df_limpo.R0r .<= 4.0, :]

# 3. Agrupamento
df_resumo = combine(groupby(df_limpo, [:R0r, :R0s])) do sdf
    pontos_unicos = sort(unique(sdf.Ponto))
    return (Lista_Pontos = join(pontos_unicos, ", "),)
end

# 4. Regresso aos círculos (tamanho ajustado para não sobrepor)
p1 = ggplot(df_resumo) +
    geom_point(
        aes(x = :R0r, y = :R0s, color = :Lista_Pontos), 
        size = 10,       # Tamanho ideal (se ainda sobrepuser, desça para 9)
        alpha = 1, shape = :circle 
    ) +
    geom_vline(xintercept = 1, color = :black, linestyle = :dash) +
    geom_hline(yintercept = 1, color = :black, linestyle = :dash) +
    labs(
        x = L"R_{0r}",
        y = L"R_{0s}"
    ) +
    scale_color_manual(
        values = c(
            "#7F3C8D", "#11A579", "#3969AC", "#F2B701", 
            "#E73F74", "#80BA5A", "#E68310", "#008695", 
            "#CF1C90", "#f97b72", "#4b4b8f", "#A5AA99"
        )
    ) + 
    meu_tema_branco

p1

ggsave("est_C1_final.png", p1)

##---------------------------------------------------------


#include("parameters_tb.jl")
include("functions_tb.jl")



# 1. Tema customizado limpo (sem grades e sem bordas na legenda)
meu_tema_branco = Theme(
    backgroundcolor = :white,
    Axis = (
        backgroundcolor = :white,
        leftspinevisible = true,
        bottomspinevisible = true,
        leftspinecolor = :black,
        bottomspinecolor = :black,
        xgridvisible = false,
        ygridvisible = false,
        xticklabelsize = 16,
        yticklabelsize = 16,
        xlabelsize = 30,
        ylabelsize = 30
    ),
    Legend = (
        framevisible = false,
        labelsize = 16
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
        p0_res = calcular_P0(β, ϕ)
        adicionar_resultado!(df_equilibrios, "P0", β, ϕ, p0_res)

        p1_res = calcular_P1(β, ϕ)
        adicionar_resultado!(df_equilibrios, "P1", β, ϕ, p1_res)

        p2_res = calcular_P2(β, ϕ)
        adicionar_resultado!(df_equilibrios, "P2", β, ϕ, p2_res)
end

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

df_limpo.R0r = round.(df_limpo.R0r, digits=2)
df_limpo.R0s = round.(df_limpo.R0s, digits=2)

df_resumo = combine(groupby(df_limpo, [:beta, :phi])) do sdf
    pontos_unicos = sort(unique(sdf.Ponto))
    return (Lista_Pontos = join(pontos_unicos, ", "),)
end

# Gráfico 1 (Principal)
p1 = ggplot(df_resumo) +

    geom_point(
        aes(x = :beta, y = :phi, color = :Lista_Pontos), 
        size = 10,       
        alpha = 1, shape = :circle 
    ) +
    geom_vline(xintercept = 4.0, color = :black, linestyle = :dash)+
    labs(
        x = L"\beta",
        y = L"\phi"
    ) +
    scale_color_manual(
        values = c(
            "#7F3C8D", "#11A579", "#3969AC", "#F2B701", 
            "#E73F74", "#80BA5A", "#E68310", "#008695", 
            "#CF1C90", "#f97b72", "#4b4b8f", "#A5AA99"
        )
    ) + 
    meu_tema_branco

# Filtros para P2 e P3
# 1. Filtro para beta == 4.0
df_check = @chain df_limpo begin
    @filter(beta == 4.0)
end

# Separação por ponto de equilíbrio
df_p0 = @filter(df_check, Ponto == "P0")
df_p1 = @filter(df_check, Ponto == "P1")
df_p2 = @filter(df_check, Ponto == "P2")

# 2. Gráfico Ir (Infectados Resistentes)
p2 = ggplot() +
    # Linhas sutis ligando os ramos de bifurcação
    #geom_line(df_p0, aes(x = :phi, y = :Ir), color = :gray70, linestyle = :dash) +
    #geom_line(df_p1, aes(x = :phi, y = :Ir), color = :gray70, linestyle = :dash) +
    #geom_line(df_p2, aes(x = :phi, y = :Ir), color = :gray70, linestyle = :dash) +
    # Pontos com formas para cada Ponto e cor para Estabilidade
    geom_point(df_p0, aes(x = :phi, y = :Ir, color = :Estabilidade),size = 10, shape = :circle) +
    geom_point(df_p1, aes(x = :phi, y = :Ir, color = :Estabilidade),  size = 10, shape = :utriangle) +
    geom_point(df_p2, aes(x = :phi, y = :Ir, color = :Estabilidade),  size = 10, shape = :diamond) +
    labs(
        x = L"\phi",
        y = L"I_r"
    ) +
    scale_color_manual(
        values = c("#E73F74", "#11A579")
    ) + 
    meu_tema_branco

# 3. Gráfico Is (Infectados Sensíveis)
p3 = ggplot() +
    #geom_line(df_p0, aes(x = :phi, y = :Is), color = :gray70, linestyle = :dash) +
    #geom_line(df_p1, aes(x = :phi, y = :Is), color = :gray70, linestyle = :dash) +
    #geom_line(df_p2, aes(x = :phi, y = :Is), color = :gray70, linestyle = :dash) +
    geom_point(df_p0, aes(x = :phi, y = :Is, color = :Estabilidade), size = 10, shape = :circle) +
    geom_point(df_p1, aes(x = :phi, y = :Is, color = :Estabilidade), size = 10, shape = :utriangle) +
    geom_point(df_p2, aes(x = :phi, y = :Is, color = :Estabilidade), size = 10, shape = :diamond) +
    labs(
        x = L"\phi",
        y = L"I_s"
    ) +
    scale_color_manual(
        values = c("#E73F74", "#11A579")
    ) + 
    meu_tema_branco


M = TidierPlots.Makie

layout_spec = p1 / (p2 | p3)
res = TidierPlots.draw_ggplot(layout_spec)
fig = res.figure # Extrai a Makie.Figure de dentro do MakieFigAxis

# Obtém o GridLayout da linha de baixo (aninhado em [2, 1] ou o layout principal)
cell = M.contents(fig.layout[2, 1])[1]
target_gl = cell isa M.GridLayout ? cell : fig.layout

# Define a proporção 1:2 (p3 com o dobro da largura de p2)
M.colsize!(target_gl, 1, M.Auto(1))
M.colsize!(target_gl, 2, M.Auto(2))

res

# 5. Salva garantindo a largura do painel
ggsave("painel_estabilidade_otimizado.png", layout_spec, width = 14, height = 9)


# Runge-Kutta

using DifferentialEquations
using Plots

# 1. Definição do Modelo de Tuberculose (7 compartimentos: S, Es, Er, Is, Ir, T, R)
function modelo_tuberculose!(du, u, p, t)
    S, Es, Er, Is, Ir, T, R = u
    β, ϕ = p

    # Equações diferenciais
    du[1] = Λ - β * S * (Is + ϕ * Ir) - μ * S
    du[2] = (1 - p_par) * β * S * Is - (δ + μ + x * β * Is) * Es
    du[3] = (1 - p_par) * ϕ * β * S * Ir - (δ + μ + x * ϕ * β * Ir) * Er
    du[4] = p_par * β * S * Is + δ * Es + x * β * Es * Is + σ * γ * T + y * β * R * Is - (k + μ + d_S) * Is
    du[5] = p_par * ϕ * β * S * Ir + δ * Er + x * ϕ * β * Er * Ir + α * γ * T + y * ϕ * β * R * Ir - (η + μ + d_R) * Ir
    du[6] = k * Is - (γ + μ) * T
    du[7] = (1 - α - σ) * γ * T + η * Ir - (y * β * Is + y * ϕ * β * Ir + μ) * R
end

# Condição inicial padrão de 7 elementos: [S, Es, Er, Is, Ir, T, R]
u0_padrao = [1000.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0]
tspan = (0.0, 100000.0)


# ==========================================
# SIMULAÇÃO 1: β = 4.0, ϕ = 0.8
# ==========================================
p1_sim = (4.0, 0.8)
prob1 = ODEProblem(modelo_tuberculose!, u0_padrao, tspan, p1_sim)
sol1 = DifferentialEquations.solve(prob1, Rosenbrock23())

Plots.plot(sol1, idxs=[4, 5], label=["Is" "Ir"], title="Infectados (β=4.0, ϕ=0.8)", xlabel="Tempo", ylabel="População")


# ==========================================
# SIMULAÇÃO 2: Ponto P1 Estável (β = 2.9, ϕ = 0.6)
# ==========================================
p2_sim = (2.9, 0.6)
prob2 = ODEProblem(modelo_tuberculose!, u0_padrao, tspan, p2_sim)
sol2 = DifferentialEquations.solve(prob2, Rosenbrock23())

Plots.plot(sol2, idxs=[4, 5], label=["Is" "Ir"], title="P1 Estável (β=2.9, ϕ=0.6)", yscale=:log10, xlabel="Tempo", ylabel="População (log)")


# ==========================================
# SIMULAÇÃO 3: Ponto P2 Estável (β = 2.1, ϕ = 0.5)
# ==========================================
p3_sim = (2.1, 0.5)
prob3 = ODEProblem(modelo_tuberculose!, u0_padrao, tspan, p3_sim)
sol3 = DifferentialEquations.solve(prob3, Rosenbrock23())

Plots.plot(sol3, idxs=[4, 5], label=["Is" "Ir"], title="P2 Estável (β=2.1, ϕ=0.5)", yscale=:log10, xlabel="Tempo", ylabel="População (log)")


sol3.u[end]