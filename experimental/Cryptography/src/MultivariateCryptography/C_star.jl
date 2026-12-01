struct C_Star
    n::Int
    m::Int 
    q::Int

    GF::FqField
    alpha::FqFieldElem
end

function instantiate_C_star(n::Int,GF,alpha)
    @req n >=3 && n!= 4 "C_star requires n>=3 and n!=4, got $n" 
    char = characteristic(GF)
    @req char==2 "C_star requires field of characteristic 2, got $char"
    m =degree(GF)
    return C_Star(n,m,2^m,GF,alpha)
end

function keygen(c_star::C_Star)
    S_1 = matrix(rand(GL(c_star.n,c_star.GF)))
    S_2 = matrix(rand(GL(c_star.n,c_star.GF)))
    s_1 = matrix(rand(c_star.GF,c_star.n))
    s_2 = matrix(rand(c_star.GF,c_star.n))
    
    pi = [] #create a valid partition of c_star.n
    while true 
        tf = true
        n_ = c_star.n
        pi = []
        while n_ != 0
            push!(pi, rand(3:n_))
            n_ += -pi[end]
            if n_ < 3
                pi[end] +=n_
                n_ = 0
            end
            if count_ones(pi[end])==1
                tf = false
                break
            end
        end
        if tf == true
            break
        end
    end
    sort!(pi)

    l_i  = []
    r_i = []
    for i=1:length(pi)
        push!(r_i,trailing_zeros(pi[i]))
        odd_part = pi[i] >> r_i[i]
        push!(l_i,div(odd_part-1,2))
    end

    b_i = []
    Theta = []
    for i=1:length(pi)
        push!(b_i,rand(1:l_i[i]))
        push!(Theta,b_i[i] << r_i[i])
    end

    L_n_i  = []
    beta_i = []
    K, x = polynomial_ring(c_star.GF,"x";cached=false)
    for i = 1:length(pi)
    
        #Creating an extension field by taking an irreducible polynomial        
        f_i = rand(K,pi[i]:pi[i])
        while is_irreducible(f_i) == false
            f_i = rand(K,pi[i]:pi[i])
        end        
        L,beta = finite_field(f_i,"b") 
        push!(L_n_i,L)
        push!(beta_i,beta)
    end
    Key_priv = (S_1,s_1,S_2,s_2,pi,Theta,L_n_i,beta_i)

    #Public Key

    pi_sum = vcat(0,[sum(pi[1:i]) for i=1:length(pi)])


    #Writing the e_i as matrices
    
    A_p = [ zero_matrix(c_star.GF,c_star.n,c_star.n) for i=1:c_star.n]# matrix(c_star.GF,zeros(c_star.GF,c_star.n,c_star.n) for i=1:c_star.n)]
    for i = 1:length(pi)
        beta = beta_i[i]^(ZZ(c_star.q)^Theta[i])
        for k = 1:pi[i]
            for l = 1:pi[i]
                lambda = [coeff(lift(K, beta_i[i]^(l-1)*beta^(k-1)),m) for m=0:(pi[i]-1)]
                for j=1:pi[i]
                    A_p[pi_sum[i]+j][k+pi_sum[i],l+pi_sum[i]] = lambda[j]
                end
            end
        end
    end


    #P_i = A_p ∘ S_1′ 
    #S_2^T A_Pk S_2:
    S_tAS = [transpose(S_1)*A_p[i]*S_1 for i=1:c_star.n]
    #s_2 A s_2 
    sAs = [transpose(s_1)*A_p[i]*s_1 for i=1:c_star.n]
    #S_t A s  
    S_tAs  =  [transpose(S_1)*A_p[i]*s_1 for i=1:c_star.n]
    #s_t A S
    s_tAS =  [transpose(s_1)*A_p[i]*S_1 for i=1:c_star.n]
        
    A_p_ = S_tAS 
    b_p_ = [s_tAS[i] + transpose(S_tAs[i]) for i=1:c_star.n]
    c_p_ = [sAs[i][1,1] for i=1:c_star.n]

    #Computation of S_2 ∘ P_

    A_p′ = []
    b_p′ = []
    c_p′ = []
 
    for i=1:c_star.n
        A = zero_matrix(c_star.GF,c_star.n,c_star.n)
        b = zero_matrix(c_star.GF,1,c_star.n)
        c = zero(c_star.GF)
         
        for j =1:c_star.n 
            A =A+(A_p_[j]*S_2[i,j]) 
            b = b+(b_p_[j]*S_2[i,j])     
            c = c+(c_p_[j]*S_2[i,j])
        end
        push!(A_p′,Matrix(A))
        push!(b_p′,b)
        push!(c_p′,c + s_2[i])
    end

    Key_pub = (A_p′,b_p′,c_p′)

    return Key_priv,Key_pub
end

function decrypt(c_star::C_Star,c::Vector{FqFieldElem},Key_priv)
    S_1 = Key_priv[1]
    s_1 = Key_priv[2]
    S_2 = Key_priv[3]
    s_2 = Key_priv[4]
    pi = Key_priv[5]
    Theta = Key_priv[6]
    L_n_i  = Key_priv[7]
    beta_i = Key_priv[8]


    #c1 = S_2′^(-1)(c)
    c_ = [c[i] - s_2[i] for i =1:c_star.n]
    c1 = solve(transpose(S_2),c_)


    pi_sum = vcat(0,[sum(pi[1:i]) for i=1:length(pi)])

    #
    c4 = []
    for i=1:length(pi)
        c2 = c1[pi_sum[i]+1:pi_sum[i]+pi[i]]
        c3 =  zero(L_n_i[i])
        for j =1:pi[i]
            c3 += c2[j]* beta_i[i]^(j-1)
        end
        #Inverse e_i
        h = invmod((1+2^(c_star.m*(Theta[i]))),2^(c_star.m*pi[i])-1)
        push!(c4,c3^h)
    end

    K, x = polynomial_ring(c_star.GF,"x";cached=false)
    c6 = []
    for i=1:length(pi)
        c5 = [coeff(lift(K,c4[i]),m) for m=0:(pi[i]-1)]
        for j=1:pi[i]
            push!(c6,c5[j])
        end
    end
    
    #c7 =  S_1′^(-1)(c6)
    c6_ = [c6[i] - s_1[i] for i =1:c_star.n]
    c7 = solve(transpose(S_1),c6_)
   
    return c7
end

function  encrypt(c_star::C_Star,msg::Vector{FqFieldElem},Key_pub)
    A_p′ = Key_pub[1]
    b_p′ = Key_pub[2]
    c_p′ = Key_pub[3]

    c = FqFieldElem[]
    for i = 1:c_star.n
        a = transpose(msg)*A_p′[i]*msg 
        b = b_p′[i]*msg
        push!(c,a+b[1]+c_p′[i])
    end
    return c
end

