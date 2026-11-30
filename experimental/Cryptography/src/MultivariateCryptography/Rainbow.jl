
struct Rainbow
    gf::Int
    mul_tab::Matrix{UInt8}
    inv_tab::Vector{UInt8}

    ov_layer::Vector{OilVinegar}
    
    u::Int
    n::Int

    v_i::Vector{Int}
    o_i::Vector{Int}
end

function instantiate_rainbow(gf::Int, v_i::Vector{Int})
    @req gf == 16 || gf == 256 "gf must be 16 or 256, got $gf"
    @req v_i[1] > 0 && all(diff(v_i) .> 0) "v_i must be positive and strictly ascending"

    u = length(v_i)
    n = v_i[end]

    n_i = [v_i[i+1]-v_i[i] for i=1:length(v_i)-1]

    mul_tab, inv_tab = Oscar._field_tables(gf)

    ov_layer = OilVinegar[]
    for i=1:u-1 
        push!(ov_layer,OilVinegar(gf,mul_tab,inv_tab,n,v_i[i+1]-v_i[i],v_i[i]))
    end
    return Rainbow(gf,mul_tab,inv_tab,ov_layer,u,n,v_i,n_i)
end 


function keygen(rainbow::Rainbow)
 
    #generating the affine bijections
    S_1 = gf_rand_mtx(rainbow.ov_layer[1],rainbow.n-rainbow.v_i[1])
    while isnothing(gauss_solve(rainbow.ov_layer[1],S_1, zeros(UInt8,rainbow.n-rainbow.v_i[1]),rainbow.n-rainbow.v_i[1]))
        S_1 = gf_rand_mtx(rainbow.ov_layer[1],rainbow.n-rainbow.v_i[1])
    end
    s_1 = reshape([gf_rand(rainbow.ov_layer[1]) for i=1:rainbow.n-rainbow.v_i[1]],rainbow.n-rainbow.v_i[1],1)
    
    S_2 = gf_rand_mtx(rainbow.ov_layer[1],rainbow.n)
    while isnothing(gauss_solve(rainbow.ov_layer[1],S_2, zeros(UInt8,rainbow.n),rainbow.n))
        S_2 = gf_rand_mtx(rainbow.ov_layer[1],rainbow.n)
    end
    s_2 = reshape([gf_rand(rainbow.ov_layer[1]) for i=1:rainbow.n],rainbow.n,1)



    #The Oil and Vinegar polynomials
    A_Pk = Matrix{UInt8}[]
    b_Pk = Matrix{UInt8}[]
    c_Pk = UInt8[]
    #Going trough the layer
    for i=1:rainbow.u-1
        Ai, bi, ci = ov_polynomials(rainbow.ov_layer[i])
        A_Pk = vcat(A_Pk,Ai)
        b_Pk = vcat(b_Pk,bi)
        c_Pk = vcat(c_Pk,ci)
    end
    #checking independency
    while independency(A_Pk,b_Pk,c_Pk,rainbow.ov_layer[1]) == false 
        for i=1:rainbow.u-1
            Ai, bi, ci = ov_polynomials(rainbow.ov_layer[i])
            A_Pk = vcat(A_Pk,Ai)
            b_Pk = vcat(b_Pk,bi)
            c_Pk = vcat(c_Pk,ci)
        end
    end 
    Key_priv = (S_1,s_1,S_2,s_2,A_Pk,b_Pk,c_Pk)


    #Public Key

    #Computation of P_ = P ∘ S_2 
    A_Pk_,b_Pk_,c_Pk_ = compose_ov_polys(rainbow.ov_layer[1],S_2,s_2,A_Pk,b_Pk,c_Pk)


    #Computation of S_1 ∘ P_

    A_Pk′ = Matrix{UInt8}[]
    b_Pk′ = Matrix{UInt8}[]
    c_Pk′ = UInt8[]

    for i=1:rainbow.n -rainbow.v_i[1]
        A = zeros(UInt8,rainbow.n,rainbow.n)
        b = zeros(UInt8,1,rainbow.n)
        c = zero(UInt8)
        
        for j =1:rainbow.n - rainbow.v_i[1]
            A = gf_mtx_add(rainbow.ov_layer[1],A,gf_mtx_mul(rainbow.ov_layer[1],A_Pk_[j],S_1[i,j]))
            b = gf_mtx_add(rainbow.ov_layer[1],b,gf_mtx_mul(rainbow.ov_layer[1],b_Pk_[j],S_1[i,j]))        
            c = gf_mul(rainbow.ov_layer[1],S_1[i,j],c_Pk_[j]) ⊻ c
        end
        push!(A_Pk′,Matrix(A))
        push!(b_Pk′,b)
        push!(c_Pk′,c ⊻ s_1[i])
    end

    Key_pub = (A_Pk′,b_Pk′,c_Pk′)

    return Key_pub,Key_priv
end


function sign(rainbow::Rainbow, msg::Vector{UInt8}, Key_priv)
    
    S_1 = Key_priv[1]
    s_1 = Key_priv[2]
    S_2 = Key_priv[3]
    s_2 = Key_priv[4]
    A_Pk = Key_priv[5]
    b_Pk = Key_priv[6]
    c_Pk = Key_priv[7]

    #msg = S_1 msg'+s_1
    msg_ = [msg[i] ⊻ s_1[i] for i =1:length(s_1)]
    msg′ = gauss_solve(rainbow.ov_layer[1],Matrix(transpose(S_1)),msg_,rainbow.n-rainbow.v_i[1])
    
    #Solving each layer
    a′ = []
    while true 

        a′ =  reshape([gf_rand(rainbow.ov_layer[1]) for i=1:rainbow.v_i[1]],rainbow.v_i[1],1)
        tf = true 
        
        for i=1:rainbow.u-1

            k1 = rainbow.v_i[i]-rainbow.v_i[1]+1
            k2 = rainbow.v_i[i+1]-rainbow.v_i[1]
            a′_ = solve_layer(rainbow.ov_layer[i],A_Pk[k1:k2],b_Pk[k1:k2],c_Pk[k1:k2],a′,msg′[k1:k2])
            if isnothing(a′_)
                tf = false 
                break
            end 
            a′ = vcat(a′,a′_)
        end
        if tf== true
            break
        end
    end
    c_ = [a′[i] ⊻ s_2[i] for i=1:length(s_2)]
    c = gauss_solve(rainbow.ov_layer[1],Matrix(transpose(S_2)),c_,length(s_2))



    return c
end

function verify(rainbow::Rainbow, sig::Vector{UInt8}, msg::Vector{UInt8}, Key_pub)
    return verify(rainbow.ov_layer[1],sig,msg,Key_pub)
end


