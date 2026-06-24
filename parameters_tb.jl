using LaTeXStrings
using LinearAlgebra
using Polynomials
using XLSX
using DataFrames
using LatinHypercubeSampling
using QuasiMonteCarlo
using ProgressMeter # Opcional: para ver o progresso (instale com Pkg.add("ProgressMeter"))
using TidierData
using Plots
using TidierPlots
import Makie.IntervalsBetween, Makie.Attributes
using Makie
using DifferentialEquations
using Plots

# 1. Parametros Demograficos
const μ = 0.01296
const Λ = 0.01296

# 2. Parametros de Contagio e Progressao
#β sera variavel
const β = 0.0
const ϕ = 0.3      
const p = 0.14   

# 3. Parametros de Evolucao da Doenca
const δ = 0.0125   
const x = 0.21    
const y = 0.40     

# 4. Parametros de Tratamento e Desfecho
const k = 6.5      
const γ = 2.0      
const σ = 0.14     
const α = 0.4745   
const η = 0.50     

# 5. Mortalidades Especificas por TB
const d_S = 0.01   
const d_R = 0.0575 
