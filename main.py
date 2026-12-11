from Bio import SeqIO
from Bio.Align import PairwiseAligner
alinha_A = PairwiseAligner()
alinha_A.mode = "global"
alinha_A.match_score = 1.0
alinha_A.mismatch_score = -1.0
alinha_A.open_gap_score = -8.0
alinha_A.extend_gap_score = -1.0
def alinha_estrela(alinha_a,alinha_a1,alinha_a2,alinha_a3,alinha_b,alinha_c,alinha_d,alinha_e):
  lista_abc = [alinha_a,alinha_a1,alinha_a2,alinha_a3]
  lista_cba = [ alinha_b,alinha_c,alinha_d,alinha_e]
  i = 0
  max_a = max(len(alinha_a),len(alinha_a1),len(alinha_a2),len(alinha_a3))
  while i < max_a :
   for j in range(4):
    lista_abc_ = lista_abc.copy()
    lista_abc_.pop(j)
    if i >= len(lista_abc[j]) or lista_abc[j][i] != "-":
        if (i < len(lista_abc_[0]) and lista_abc_[0][i] == "-") or (i < len(lista_abc_[1]) and lista_abc_[1][i] == "-") or (i < len(lista_abc_[2]) and lista_abc_[2][i] == "-"):
         lista_abc[j] =  lista_abc[j][:i] + "-" +  lista_abc[j][i:]
         lista_cba[j] = lista_cba[j][:i] + "-" + lista_cba[j][i:]
   i += 1
   max_a = max(len(lista_abc[0]),len(lista_abc[1]),len(lista_abc[2]),len(lista_abc[3]))
  return lista_abc[0],lista_cba[0],lista_cba[1],lista_cba[2],lista_cba[3]
def arquivo(st,gene):
    alvo_tag = f"[gene={gene}]"
    for record in SeqIO.parse(st, "fasta"):
     if alvo_tag in record.description:
       return str(record.seq)
def identidade(str1,str2):
    tam = 0
    match = 0
    for a ,b in zip(str1,str2) :
      if a == "-" and b == "-" :
         continue
      tam += 1
      if a == b :
       match += 1
    return round(match/tam * 100 , 2)
def alinha(s,t) :
 melhor = alinha_A.align(s,t)[0]
 return str(melhor[0]),str(melhor[1])
def comparacao_genes(s,w,t,y,z,gene):
 lista_A = [s,w,t,y,z]
 matriz_A = [[0 for _ in range(5)] for _ in range(5)]
 soma = 0
 lista_B = []
 lista_C = [0,1,2,3,4]
 for i in range(0,5) :
  for j in range (0,5) :
    if i == j :
      continue
    else:
     matriz_A[i][j] = alinha_A.score(lista_A[i],lista_A[j])
     soma += matriz_A[i][j]
     if j == 4 :
      lista_B.append(soma)
      soma = 0
 index_A = lista_B.index(max(lista_B))
 lista_C.remove(index_A)
 alinha_a,alinha_b = alinha(lista_A[index_A],lista_A[lista_C[0]])
 alinha_a1,alinha_c = alinha(lista_A[index_A],lista_A[lista_C[1]])
 alinha_a2,alinha_d =  alinha(lista_A[index_A],lista_A[lista_C[2]])
 alinha_a3,alinha_e = alinha(lista_A[index_A],lista_A[lista_C[3]])
 alinha_a,alinha_b,alinha_c,alinha_d,alinha_e = alinha_estrela(alinha_a, alinha_a1,alinha_a2,alinha_a3,alinha_b,alinha_c,alinha_d,alinha_e)
 lista_A[index_A] = alinha_a
 lista_A[lista_C[0]] = alinha_b
 lista_A[lista_C[1]] = alinha_c
 lista_A[lista_C[2]] = alinha_d
 lista_A[lista_C[3]] = alinha_e
 matriz_D = ["Maribacter aestuarii","Maribacter halichondriae","Maribacter cobaltidurans","Maribacter dokdonensis","Maribacter hydrothermalis"]
 for i in range(5):
    lista_A[i] = lista_A[i].replace("-","_")
 print(f"Maribacter aestuarii {gene}       :" ,lista_A[0])
 print(f"Maribacter halichondriae {gene}   :", lista_A[1])
 print(f"Maribacter cobaltidurans {gene}   :", lista_A[2])
 print(f"Maribacter dokdonensis {gene}     :", lista_A[3])
 print(f"Maribacter hydrothermalis {gene}  :", lista_A[4])
 with open("saida.txt","a",encoding="utf-8") as saida:
     print(f"Maribacter aestuarii {gene} :\n", lista_A[0],file=saida)
     print(f"Maribacter halichondriae {gene} :\n", lista_A[1],file=saida)
     print(f"Maribacter cobaltidurans {gene} :\n", lista_A[2],file=saida)
     print(f"Maribacter dokdonensis {gene} :\n", lista_A[3],file=saida)
     print(f"Maribacter hydrothermalis {gene} :\n", lista_A[4],file=saida)
 for i in range(0,5) :
  for j in range (0,5) :
    if i == j or i > j :
      continue
    else:
     print(f"Identidade Par-a-Par entre o gene {gene} da {matriz_D[i]} e o gene {gene} da {matriz_D[j]} é de :" , identidade(lista_A[i],lista_A[j]),"%")
     with open("saida.txt", "a", encoding="utf-8") as saida:
      print(f"Identidade Par-a-Par entre o gene {gene} da {matriz_D[i]}\n e o gene {gene} da {matriz_D[j]} é de :", identidade(lista_A[i], lista_A[j]), "%",file=saida)
with open("saida.txt", "w", encoding="utf-8") as saida:
  saida.write("Resultado do alinhamento estrela e identidade Par-a-Par : ")
print("Resultado do alinhamento estrela e identidade Par-a-Par : ")
s_dna_A = arquivo("Maribacter_aestuarii.fna","dnaA")
w_dna_A  = arquivo("Maribacter_halichondriae.fna","dnaA")
t_dna_A = arquivo("Maribacter_cobaltidurans.fna","dnaA")
y_dna_A = arquivo("Maribacter_dokdonensis.fna","dnaA")
z_dna_A = arquivo(".Maribacter_hydrothermalis.fna","dnaA")
s_dna_B = arquivo("Maribacter_aestuarii.fna","dnaB")
w_dna_B  = arquivo("Maribacter_halichondriae.fna","dnaB")
t_dna_B = arquivo("Maribacter_cobaltidurans.fna","dnaB")
y_dna_B = arquivo("Maribacter_dokdonensis.fna","dnaB")
z_dna_B = arquivo(".Maribacter_hydrothermalis.fna","dnaB")
s_gyrB = arquivo("Maribacter_aestuarii.fna","gyrB")
w_gyrB = arquivo("Maribacter_halichondriae.fna","gyrB")
t_gyrB = arquivo("Maribacter_cobaltidurans.fna","gyrB")
y_gyrB = arquivo("Maribacter_dokdonensis.fna","gyrB")
z_gyrB = arquivo(".Maribacter_hydrothermalis.fna","gyrB")
comparacao_genes(s_dna_A,w_dna_A,t_dna_A,y_dna_A,z_dna_A,"dnaA")
comparacao_genes(s_dna_B,w_dna_B,t_dna_B,y_dna_B,z_dna_B,"dnaB")
comparacao_genes(s_gyrB,w_gyrB,t_gyrB,y_gyrB,z_gyrB,"gyrB")






