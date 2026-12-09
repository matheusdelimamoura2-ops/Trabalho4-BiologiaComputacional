from Bio import SeqIO
from Bio.Align import PairwiseAligner
alinha_A = PairwiseAligner()
alinha_A.mode = "global"
alinha_A.match_score = 1.0
alinha_A.mismatch_score = -1.0
alinha_A.open_gap_score = -8.0
alinha_A.extend_gap_score = -1.0
def alinha_estrela(alinha_a,alinha_a1,alinha_a2,alinha_a3,alinha_b,alinha_c,alinha_d,alinha_e):
  i = 0
  while i < max(len(alinha_a), len(alinha_a1), len(alinha_a2), len(alinha_a3)):
   if i >= len(alinha_a) or alinha_a[i]  != "-" :
    if (i < len(alinha_a1) and alinha_a1[i] == "-") or (i < len(alinha_a2) and alinha_a2[i] == "-") or (i < len(alinha_a3) and alinha_a3[1] == "-") :
       alinha_a = alinha_a[:i] + "-" + alinha_a[i:]
       alinha_b = alinha_b[:i] + "-" + alinha_b[i:]
   if i >= len(alinha_a1) or alinha_a1[i]  != "-" :
    if (i < len(alinha_a) and alinha_a[i] == "-") or (i < len(alinha_a2) and alinha_a2[i] == "-") or (i < len(alinha_a3) and alinha_a3[1] == "-") :
       alinha_a1 = alinha_a1[:i] + "-" + alinha_a1[i:]
       alinha_c = alinha_c[:i] + "-" + alinha_c[i:]
   if i >= len(alinha_a2) or alinha_a2[i]  != "-" :
    if (i < len(alinha_a) and alinha_a[i] == "-") or (i < len(alinha_a1) and alinha_a1[i] == "-") or (i < len(alinha_a3) and alinha_a3[1] == "-"):
       alinha_a2 = alinha_a2[:i] + "-" + alinha_a2[i:]
       alinha_d = alinha_d[:i] + "-" + alinha_d[i:]
   if i >= len(alinha_a3) or alinha_a3[i] != "-":
    if (i < len(alinha_a) and alinha_a[i] == "-") or (i < len(alinha_a1) and alinha_a1[i] == "-") or (i < len(alinha_a2) and alinha_a2[1] == "-") :
        alinha_a3 = alinha_a3[:i] + "-" + alinha_a3[i:]
        alinha_e = alinha_e[:i] + "-" + alinha_e[i:]
   i += 1
  return alinha_a,alinha_b,alinha_c,alinha_d,alinha_e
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
 alinha_0,alinha_s = alinha(lista_A[index_A],lista_A[lista_C[0]])
 alinha_1,alinha_t = alinha(lista_A[index_A],lista_A[lista_C[1]])
 alinha_2,alinha_y =  alinha(lista_A[index_A],lista_A[lista_C[2]])
 alinha_3,alinha_z = alinha(lista_A[index_A],lista_A[lista_C[3]])
 alinha_0,alinha_s,alinha_t ,alinha_y,alinha_z = alinha_estrela(alinha_0, alinha_1,alinha_2,alinha_3,alinha_s,alinha_t,alinha_y,alinha_z)
 lista_A[index_A] = alinha_0
 lista_A[lista_C[0]] = alinha_s
 lista_A[lista_C[1]] = alinha_t
 lista_A[lista_C[2]] = alinha_y
 lista_A[lista_C[3]] = alinha_z
 print(f"Maribacter aestuarii {gene}       :" ,lista_A[0])
 print(f"Maribacter halichondriae {gene}   :", lista_A[1])
 print(f"Maribacter cobaltidurans {gene}   :", lista_A[2])
 print(f"Maribacter dokdonensis {gene}     :", lista_A[3])
 print(f"Maribacter hydrothermalis {gene}  :", lista_A[4])
 matriz_D = ["Maribacter aestuarii","Maribacter halichondriae","Maribacter cobaltidurans","Maribacter dokdonensis","Maribacter hydrothermalis"]
 for i in range(0,5) :
  for j in range (0,5) :
    if i == j or i > j :
      continue
    else:
     print("Identidade Par-a-Par entre a",matriz_D[i],"e a",matriz_D[j],"é :" , identidade(lista_A[i],lista_A[j]),"%")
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






