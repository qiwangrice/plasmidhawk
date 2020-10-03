# STEP1: load trained model
model = load_model('best_model.h5')
print("Loaded model")
print(model.summary())
model.compile(loss='categorical_crossentropy', optimizer='adam', metrics=["accuracy"])

cl_weight = pickle.load(open('class_weight.out', 'rb'))
val_pi_labels_onehot = np.load('test_pi_labels_onehot.out.npy')
val_dna_seqs = pickle.load(open('val_dna_seqs.out', 'rb'))
val_dna_seqs_onehot = np.transpose(convert_onehot2D(val_dna_seqs), axes=(0,2,1))
test_pi_labels = pickle.load(open('test_pi_labels.out', 'rb'))
test_pi_labels_onehot = np.load('test_pi_labels_onehot.out.npy')
test_dna_seqs = pickle.load(open('test_dna_seqs.out', 'rb'))
test_dna_seqs_onehot = np.transpose(convert_onehot2D(test_dna_seqs), axes=(0,2,1))

# STEP2: compute validation accuracy
print("Validation accuracy")  
#start = time.time()
val_scores = model.evaluate(val_dna_seqs_onehot, val_pi_labels_onehot, verbose = 1)
#end = time.time()
#print("Validation time = ", end-start)
print("%s: %.2f%%" % (model.metrics_names[1], val_scores[1]*100))

# STEP3: compute testing accuracy
print("Testing accuracy")
#start = time.time()
test_scores = model.evaluate(test_dna_seqs_onehot, test_pi_labels_onehot, verbose = 1)
#end = time.time()
#print("Testing time = ", end-start)
print("%s: %.2f%%" % (model.metrics_names[1], test_scores[1]*100))


#STEP4: Lab prediction
# len(ranking_per_test_plasmid): no. of pl in test data set
ranking_per_test_plasmid = np.zeros(test_dna_seqs_onehot.shape[0])
#len(lab_num_correct_test_plasmid): no. of labs
lab_num_correct_test_plasmid = np.zeros(test_pi_labels_onehot.shape[1])
# compute the ranking of the correct lab for each plasmid
# compute the number plasmids correct per lab
for i in range(test_dna_seqs_onehot.shape[0]):
    predicted_vector = model.predict(np.expand_dims(test_dna_seqs_onehot[i], axis=0),verbose=0)[0]
    actual_index = np.argmax(test_pi_labels_onehot[i]) 
    #sort predicted_vector based on value & output index
    predicted_argsort = np.argsort(predicted_vector)
    
    #np.where(predicted_argsort==actual_index)[0][0] : the true pl rank in the prediction 
    # (X - 896 )*-1 : true prediciton = 1
    ranking_per_test_plasmid[i] = (np.where(predicted_argsort==actual_index)[0][0] - 896)*-1
    
    # true prediction 
    if ranking_per_test_plasmid[i] == 1:
        lab_num_correct_test_plasmid[actual_index] += 1
