#pragma once

#include "ModulesStates/StatesR_T.h"
#include "ModulesStates/StatesK_T.h"
#include "ModulesStates/StatesR_H.h"
#include "basicFunctions.h"

template<class StatesArrType> class LanczosSolver{
	public:
	void lanczos_energy(
        std::vector<double>* fundState_lanczos_basis, vType* init_vector,
        StatesArrType* sArr, std::vector<double>* alpha,
        std::vector<double>* beta, double* fund_energy, int* iter, int* deg,
        double epsilon=EPSILON_LANCZOS) {
		/*******************************************************
		* Computes the alpha/beta of the tridiagonal matrix and find the
        * converged fund energy and fund vector in the reduced space.
		*
		* Parameters
		* ----------
		* fund_state_lanczos_basis	: (std::vector<double>*) fundamental eigen
        *                                           vector in the Lanczos basis
		* init_vector				: (double) initial vector |phi_0>
		* sArr						: (StatesArrType) array of states object
		* alpha						: (std::vector<double>*) alphas
		* beta						: (std::vector<double>*) betas
		* fund_energy				: (double*) fundamental energy receptacle
		* iter						: (int*) number of iterations done
		* deg						: (int*) degeneracy of the fund vector
		* epsilon					: (double) convergence precision
		*
		* Returns
		* -------
		* NONE
		*******************************************************/
        //Number of states
		sType size = sArr->get_length();
		//Sets size of alpha and beta
		alpha->clear();	alpha->reserve(*iter);
		beta->clear();	beta->reserve(*iter);

		//Two main vectors
		std::vector<vType> r(init_vector, init_vector + size);
		std::vector<vType> q(size);

		//Energies to converge
		double prev_iter_energy = 10e10;
		double energy = 10e5;

		sType current_iteration = 1;
		bool converged = false;

		while (!converged) {
            //Normalization
			if (beta->size()) {
                double beta_m1 = 1/beta->back();
                double minus_beta = -beta->back();
                scal_blas(&size, &beta_m1, r.data());
                scal_blas(&size, &minus_beta, q.data());
			}

			std::vector<vType> H_tmp(size);
			//Applies the vector r on the matrix H and stores it in H_tmp
			sArr->H(H_tmp.data(), r.data());

			axpy_blas(&size, H_tmp.data(), q.data());//q = q + H*r

			//swap q <-> r
			swap_blas(&size, q.data(), r.data());

            std::complex<double> dot_product = dot_blas(&size, q.data(), r.data());
			alpha->push_back(dot_product.real());

            //r = r - q*alpha
            vType minus_alpha = -alpha->back();
			axpy_blas(&size, q.data(), r.data(), minus_alpha);

			beta->push_back(nrm2_blas(&size, r.data()));

			//Arrays for tridiag solve
			double* arr_a = new double[alpha->size()];
			double* arr_b = new double[beta->size()];
			std::copy(alpha->begin(), alpha->end(), arr_a);
			std::copy(beta->begin(), beta->end(), arr_b);

			//Parameters for solver
			char jobs = 'V';
			int n = current_iteration;
			int info;
			double* vecs = new double[n*n];
			double* work = new double[2*n];

			//Solving Energy
			dstev_(&jobs, &n, arr_a, arr_b, vecs, &n, work, &info);
			//Fund energy

			prev_iter_energy = energy;
			energy = arr_a[0];


			if (abs(prev_iter_energy - energy) < epsilon
                && current_iteration > 3) {
				converged = true;
                //Check degeneracy
				*deg = deg_fundamental_check(arr_a, n);
				fundState_lanczos_basis->clear();
				*fundState_lanczos_basis = std::vector<double>(vecs,
                                                              vecs + n*(*deg));
			}
            else if (current_iteration == size) {
				converged = true;
                //Check degeneracy
				*deg = deg_fundamental_check(arr_a, n);
				fundState_lanczos_basis->clear();
				*fundState_lanczos_basis = std::vector<double>(vecs,
                                                              vecs + n*(*deg));
			}

			delete[] vecs; delete[] work; delete[] arr_a; delete[] arr_b;

			if (current_iteration%10 == 0 && verbose > 4) {
                printf("\rLanczos energy iteration : %4ld\tdE = %1.5e",current_iteration,abs(prev_iter_energy - energy));
                fflush(stdout);
			}
			current_iteration++;

		}
		if (verbose > 4) {
			std::cout << "\nLanczos iteration used : "
                << current_iteration << std::endl;
		}
		*iter = current_iteration;
		*fund_energy = energy;
	}
	void lanczos_vectors(
        std::vector<double>* fundState_lanczos_basis, vType* gs,
        StatesArrType* sArr, std::vector<double>* alpha,
        std::vector<double>* beta, int* deg) {
		/*******************************************************
		* Convert the fund vector in the reduced space to the original space.
		*
		* Parameters
		* ----------
		* fund_state_lanczos_basis	: (std::vector<double>*) fundamental eigen
        *                                           vector in the Lanczos basis
		* gs						: (double) initial vector |phi_0> and on
        *                                                   out groundstate
		* sArr						: (StatesArrType) array of states object
		* alpha						: (std::vector<double>*) alphas
		* beta						: (std::vector<double>*) betas
		* deg						: (int*) degeneracy of the fund vector
		*
		* Returns
		* -------
		* NONE
		*******************************************************/
		sType size = sArr->get_length();
		int size_proj = alpha->size();

		std::vector<vType> r(gs, gs + size);
		std::vector<vType> q(size);

		for (int d = 0; d < *deg; d++) {
            double scal = fundState_lanczos_basis->at(size_proj*d);
            scal_blas(&size, &scal, gs + d*size);
        }


		for (unsigned int j = 1; j < fundState_lanczos_basis->size(); j++) {
			std::vector<vType> H_tmp(size);
			sArr->H(H_tmp.data(), r.data());

			axpy_blas(&size, H_tmp.data(), q.data());	//q = q + H*r

            //r = r - q*alpha
            vType minus_alpha = -alpha->at(j-1);
			axpy_blas(&size, r.data(), q.data(), minus_alpha);
			for (unsigned int i = 0; i < r.size(); i++) {
				vType tmp = r[i];
				r[i] = q[i]/beta->at(j-1);
				q[i] = -beta->at(j-1)*tmp;
			}

			for (int d = 0; d < *deg; d++) {
                vType scal = fundState_lanczos_basis->at(j + size_proj*d);
                //r = r - q*alpha
				axpy_blas(&size, r.data(), gs + d*size, scal);
			}
			if (j%10 == 0 && verbose > 4) {

                print_iteration(j,"Lanczos vector iteration :");
			}
		}
	}
	double lanczos_algorithm(
        std::vector<vType>* fundState, StatesArrType* sArr, int* deg,
        double epsilon = EPSILON_LANCZOS) {
		/*************************************************
		* Redefines a given matrix with the Lanczos Algorithm without needing the Hamiltonian matrix
		*
		* Parameters
		* ----------
		* fundState	: (std::vector<double>*) fundamental state of the system
		* sArr		: (StatesArr*) States used in the subspace
		* deg			: (int*) degeneracy counter
		* epsilon		: (double) Convergence acceptability
		*
		* Returns
		* -------
		* currentEnergy : (double) fundamental energy of the system
		***************************************************/
		if(verbose == -1) std::cout
            << "double lanczosAlgorithm(double...) called"<<std::endl;

		double fundEnergy;
		std::vector<double> alpha, beta;
		std::vector<double> fundState_lanczosBasis;
		int nIterations = 1000;

		// Random Initial Vector
		initial_vector(sArr->get_length(), fundState->data());

		lanczos_energy(&fundState_lanczosBasis, fundState->data(), sArr, &alpha,
                &beta, &fundEnergy, &nIterations, deg, epsilon);
		if (verbose > 9) std::cout<<"DEGENERACY:"<<*deg<<std::endl;

		//Increase the size of the fundState according to the degeneracy
		for (int i = 1; i < *deg; i++) {
			fundState->insert(fundState->end(), fundState->begin(),
                     fundState->begin() + sArr->get_length());
		}
		lanczos_vectors(&fundState_lanczosBasis, fundState->data(), sArr,
                 &alpha, &beta, deg);

		return fundEnergy;
	}


	std::vector<double> band_lanczos_algorithm(
        std::vector<vType>* vk, uInt n_bk, sType len_bk,
        StatesArrType* sArr, uInt* nIter,
        std::vector<vType>* sub_space_vectors,
        std::vector<vType>* product_c_omega, double dtol = 10e-10){
		/*************************************************
		* Band lanczos algorithm
		*
		* Parameters
		* ----------
		* vk				: (std::vector<double>*) The n_bk initial vectors
		* n_bk				: (uInt) number of band vectors
		* len_bk			: (sType) length of the vectors
		* sArr				: (StatesArrType*) states array
		* nIter				: (uInt*) band lanczos iteration done
		* sub_space_vectors	: (std::vector<double>* )
		* product_c_omega	: (std::vector<double>*) <Omega|c|phi>
		* dtol				: (double) convergence tolerance
		*
		*
		* Returns
		* -------
		* energies : (std::vector<double>) energies of the band matrix
		***************************************************/
		if(verbose == -1) std::cout
            << "double bandLanczosAlgorithm(...) called"<<std::endl;

		//Number of elements in array_bk
		product_c_omega->reserve(n_bk*5);
		std::vector<vType> temp(n_bk* *nIter, 0);
		*product_c_omega = temp;

		//MinEnergy
		double previous_energy = 1000;
		std::vector<double> energies;

		//Indexes of deflation
		std::vector<int> index_array; index_array.reserve(n_bk);
		//(1) Orthogonal basis
		double* zero = new double[len_bk]();
		std::vector<vType> bk(vk->begin(), vk->end());

		//(2) number of maximum deflation
		int pc = n_bk;
		int M0 = 2 * n_bk +1;

		for (int i = pc; i < M0; i++)
			vk->insert(vk->end(), zero, zero + len_bk);

		int iterations = *nIter;

		//Elements for the new matrixes
		vType* t_jpc = new vType[iterations * iterations]();
		vType* s_jpc = new vType[iterations * iterations]();

		int j = 0;
		for (j = 0; j < iterations; j++){
			if(j%10 == 0 && verbose > 4)
                print_iteration(j,"Band Lanczos iteration :");
			if(verbose > 99){
				for (int i = 0; i < M0; i++){
					double nn = nrm2_blas(&len_bk, vk->data() + i*len_bk);
					std::cout << "vec[" << i << "] = " << to_string_precise(nn)
                        << std::endl;
				}
			}
			//(3) Norm of the v_j vector
			double v_norm = nrm2_blas(&len_bk, vk->data() + (j%M0)*len_bk);
			//(4) Is the v_j vector negligeable
			if (v_norm <= dtol) {
				if (verbose > 9) std::cout << "DELFLATION" << std::endl;
				//Add index the deflated array
				if (j - pc >= 0) index_array.push_back(j - pc);//(a)
				//Erase current vector cause negligeable
				pc--;//(b)
				for (int q = 0; q < pc; q++) {
					std::copy(
                        vk->begin() + ((j+1+q)%M0) * len_bk,
                        vk->begin() + ((j+1+q)%M0 +1) * len_bk,
                        vk->begin() + ((j+q)%M0) * len_bk);
				}
				std::copy(zero, zero + len_bk,
                                        vk->begin() + ((j + pc)%M0) * len_bk);
				if (pc == 0) break;
				j--;
				continue;//(d)
			}
			//(5) Normalize v_j
			double t_m1 = 1 / v_norm;
            scal_blas(&len_bk, &t_m1, vk->data() + (j%M0) * len_bk);

			//Add terms to t matrix
			if (j >= pc) {t_jpc[j * iterations + j - pc] = v_norm;}

			//Qmatrix product requirements <phi|c_mu|Omega>
			vType dot_product;
			for (uInt k = 0; k < n_bk; k++) {
				dot_product = dot_blas(&len_bk, bk.data() + k * len_bk,
                                         vk->data() + (j%M0) * len_bk);

				(*product_c_omega)[k * *nIter + j] = dot_product;
			}

			//(6) Makes all the next vectors orthogonal to vj
			for (int k = j + 1; k < j + pc; k++) {
				//Dot product between vj and vk
				vType vjvk;
				vjvk = dot_blas(&len_bk, vk->data() + (j%M0) * len_bk,
                                  vk->data() + (k%M0) * len_bk);

				//Makes orthogonality
				vType a = - vjvk;
				axpy_blas(&len_bk, vk->data() + len_bk * (j%M0),
                      vk->data() + len_bk * (k%M0), a);

				//Adding to the new element matrix
				if (k >= pc) {t_jpc[j * iterations + k - pc] = vjvk;}
			}

			//(7) Projection of the matrix
			//Applies matrix according to the States used
			std::copy(zero, zero + len_bk, vk->data() + (j + pc)%M0 * len_bk);
			sArr->H(vk->data() + ((j + pc)%M0) * len_bk,
                    vk->data() + (j%M0) * len_bk);

			//(8)Make sure that the new vector is othogonal to the previous ones
			int k0 = 0;
			if (k0 < j - pc) {k0 = j-pc;}
			for (int k = k0; k < j; k++){
				//Makes t_jpc hermitian
				t_jpc[k * iterations + j] = std::conj(t_jpc[j * iterations + k]);
				vType a = -t_jpc[k * iterations + j];
			    axpy_blas(&len_bk, vk->data() + len_bk * (k%M0),
                      vk->data() + len_bk * ((j + pc)%M0), a);
			}

			//(9) Removes from the new vector created in (9),
            //    the removed indexes and the current vector
			std::sort(index_array.begin(), index_array.end());

			////Deflated indexes
			for (unsigned long k = 0; k < index_array.size(); k++) {
				if(index_array.at(k) != j) continue;

				vType dot_product;
				dot_product = dot_blas(
                    &len_bk, vk->data() + (index_array.at(k)%M0) * len_bk,
                    vk->data() + ((j + pc)%M0) * len_bk);
				t_jpc[index_array.at(k) * iterations + j] = dot_product;

				vType a = -t_jpc[index_array.at(k) * iterations + j];
				axpy_blas(&len_bk, vk->data() + len_bk * (index_array.at(k)%M0),
                            vk->data() + len_bk * ((j + pc)%M0), a);
			}

			////Diag element t(j,j)
			vType VkVjpc, temp_minus;
			VkVjpc = dot_blas(&len_bk, vk->data() + (j%M0) * len_bk,
                                vk->data() + ((j + pc)%M0) * len_bk);
			t_jpc[j *iterations +j] = VkVjpc;

			temp_minus = -VkVjpc;
			axpy_blas(&len_bk, vk->data() + len_bk * (j%M0),
                  vk->data() + len_bk * ((j + pc)%M0), temp_minus);

			//(10) Manages Deflation
			for (unsigned long k = 0; k < index_array.size(); k++) {
                vType temp = t_jpc[index_array.at(k) * iterations + j];
                    s_jpc[j * iterations + index_array.at(k)] = conj<vType>(temp);
			}
			if ((j+1)%n_bk == 0 && j >= ((int)n_bk-1)) {
				int jj = j+1;
				//(11) Creates the T_j matrix to solve
				vType* T_jPr = new vType[jj * jj]();
				for (int i = 0; i < jj; i++) {
					for (int l = i; l < jj; l++) {
						T_jPr[i * jj + l] = t_jpc[i * iterations + l]
                                            + s_jpc[i * iterations + l];
                        //Symetric matrix
						if (i != l) {
                            T_jPr[l * jj + i] = t_jpc[l * iterations + i]
                                + s_jpc[l * iterations + i];
                        }
					}
				}

				//(12) Solve T_j to check for convergence only eigen values
				double* eigen_values = new double[jj];
				//Tools for dsyev
                conj_v(T_jPr, jj*jj);
				heev_lapack('N', 'U', &jj, T_jPr, eigen_values);
				delete[] T_jPr;
				//Delete dsyev tools

				double current_energy = eigen_values[0];

				//Checks if the lowest eigen value has converged
				if ((abs(current_energy - previous_energy) < dtol
                        || (((int)len_bk - jj) < (int)n_bk)) && j>21) {
					delete[] eigen_values;
					break;
				}
				previous_energy = current_energy;
				delete[] eigen_values;
			}//END OF IF
		}//End of For

		//Finds eigen vectors
		int jj = j+1;
        std::cout<<"SIZE:"<<jj<<std::endl;
		vType* T_jPr = new vType[jj * jj]();
		///Create the T_j matrix
		for (int i = 0; i < jj; i++) {
			for (int l = i; l < jj; l++) {
				T_jPr[i * jj + l] = t_jpc[i * iterations + l]
                                    + s_jpc[i * iterations + l];
				if (i != l) {
                    T_jPr[l * jj + i] = t_jpc[l * iterations + i]
                                        + s_jpc[l * iterations + i];
                }
			}
		}

		double* eigen_values = new double[jj];

		///Tools for dsyev
        conj_v(T_jPr, jj*jj);
		heev_lapack('V','U',&jj,T_jPr,eigen_values);
		///Delete tools for dsyev

		///Put the energies and the eigen vectors in vector
		energies = std::vector<double>(eigen_values, eigen_values + jj);
		*sub_space_vectors = std::vector<vType>(T_jPr, T_jPr + jj * jj);

		if(verbose > 4) std::cout << "\nBand Lanczos number of iteration until"
                                  << " convergence : "<< j+1 << std::endl;
		for (int i = n_bk - 1; i >= 0; i--) {
			product_c_omega->erase(product_c_omega->begin() + jj + i * *nIter,
                          product_c_omega->begin() + *nIter * (i + 1));
		}
		*nIter = jj;
		delete[] t_jpc; delete[] s_jpc;
		delete[] eigen_values; delete[] T_jPr;
		delete[] zero;
		return energies;
	}


	std::vector<double> band_lanczos_algorithm2(
        std::vector<vType>* bk, uInt n_bk, sType len_bk,
        StatesArrType* sArr, uInt* max_iter_BL,
        std::vector<vType>* sub_space_vectors,
        std::vector<vType>* product_c_omega, double dtol = 10e-10){
		/*************************************************
		* Band lanczos algorithm
		*
		* Parameters
		* ----------
		* vk				: (std::vector<double>*) The n_bk initial vectors
		* n_bk				: (uInt) number of band vectors
		* len_bk			: (sType) length of the vectors
		* sArr				: (StatesArrType*) states array
		* nIter				: (uInt*) band lanczos iteration done
		* sub_space_vectors	: (std::vector<double>* )
		* product_c_omega	: (std::vector<double>*) <Omega|c|phi>
		* dtol				: (double) convergence tolerance
		*
		*
		* Returns
		* -------
		* energies : (std::vector<double>) energies of the band matrix
		***************************************************/
		if(verbose == -1) std::cout
            << "double bandLanczosAlgorithm(...) called"<<std::endl;

        std::cout<<"AA"<<std::endl;

        int i,j,k;
        int nd=0; //number of deflated vectors
        int nvec; //number of vectors currently allocated
        int nvec_max; //maximum number of vectors currently allocated

        //double accur_deflation = global_double("accur_deflation");
        //double accur_band_lanczos = global_double("accur_band_lanczos");
        //if(accur_band_lanczos<0.0) accur_band_lanczos = 0.0;
        //size_t max_iter_BL = global_int("max_iter_BL");

        //double band_lanczos_minimum_gap = global_double("band_lanczos_minimum_gap");
        //bool no_degenerate_BL = global_bool("no_degenerate_BL");

        sType dim = len_bk;


        // make sure the targeted number of iterations is a multiple of the number of starting vectors
        int pc = n_bk;
        uInt M0 = 2000;
        if(M0 > *max_iter_BL) M0 = *max_iter_BL;
        int M0p = M0/n_bk;
        M0p++;
        M0p *= n_bk;
        M0 = M0p-pc;

        std::vector<std::vector<vType>> v;  // trial and orthogonalized vectors
        v.assign(M0p,std::vector<vType>(len_bk));

        std::vector<int> I = std::vector<int>(M0p);
        std::vector<std::vector<vType>> t(M0,std::vector<vType>(M0));
        std::vector<std::vector<vType>> P(M0,std::vector<vType>(len_bk));
        std::vector<int> def(M0);

        std::vector<std::vector<vType>> phi;
        phi.assign(n_bk,std::vector<vType>(len_bk));


        // step (1)
        for(i=0; i<n_bk; ++i){
            for(j=0; j<dim; ++j){
                phi[i][j] = *(bk->data() + i*n_bk+j);
                v[i][j] = *(bk->data() + i*n_bk+j);
            }
        }
        nvec = 2*pc;
        nvec_max = nvec;

        // main loop over j
        bool converged = false;
        double ev_old=1e12;
        for(j=0; j<M0; ++j){
            std::cout<<"nvec:"<<nvec<<std::endl;
            std::cout<<"j"<<j<<std::endl;
			double z = nrm2_blas(&len_bk, v[j].data());
            std::cout<<"4"<<std::endl;
            if(z < dtol){	// need to deflate vector (step (4))
                if(verbose) std::cout << "deflating vector no " << j << std::endl;
                if(j >= pc){		// step (4a) [adjusted]
                    I[nd] = j-pc;	// note : at any time, j > indices in I[]
                    def[j-pc] = 1;
                    nd++;
                }
                pc--;			// step (4b)
                if(pc==0) break;
                //erase(v[j]);	// freeing memory
                v[j].clear();
                std::vector<vType>().swap(v[j]);

                nvec--;
                for(k=j; k<j+pc; ++k) {	// step (4c)
                    v[k] = v[k+1];
                }
                //erase(v[j+pc]);
                v[j+pc].clear();
                std::vector<vType>().swap(v[j+pc]);

                j--; continue;		// step (4d)
            }
            std::cout<<"5"<<std::endl;
            //v[j] *= 1.0/z;
            double _z = 1/z;
            scal_blas(&dim, &_z, v[j].data());
            if(j>=pc){
                t[j][j-pc] = z;  // step (5)
            }

            std::cout<<"?"<<std::endl;
            std::cout<<v.size()<<std::endl;
            std::cout<<phi.size()<<std::endl;
            // dot products with the starting vectors
            for(k=0; k<phi.size(); ++k) {
                vType p = dot_blas(&dim, phi[k].data(), v[j].data());

                std::cout<<p<<std::endl;
                P[k][j] = p; //phi[k]*v[j]
            }

            std::cout<<"6"<<std::endl;
            size_t jm = j+pc;
            for(k=j+1; k<jm; ++k) {	// step (6)
                vType zz = dot_blas(&dim, v[j].data(), v[k].data());
                axpy_blas(&len_bk, v[j].data(), v[k].data(), -zz);
                //mult_add(-zz, v[j], v[k]); // v_k = v_k - (v_j*.v_k) v_j
                if(k>=pc){
                    t[j][k-pc] = zz;
                }
            }

            std::cout<<"7"<<std::endl;
            // step (7)
            v[j+pc].resize(dim); nvec++;
            if(nvec > nvec_max) nvec_max = nvec;
            sArr->H(v[j].data(),v[j+pc].data());
            //H.mult_add(v[j],v[j+pc]);


            std::cout<<"8"<<std::endl;
            int k0 = 0;	// step (8)
            if(j>pc){
                k0 = j-pc;
                if(def[k0-1]==0){ // freeing memory on the way
                    //erase(v[k0-1]);
                    v[k0-1].clear();
                    std::vector<vType>().swap(v[k0-1]);
                    nvec--;
                }
            }
            for(k=k0; k<j; ++k){
                t[k][j] = std::conj(t[j][k]);
                axpy_blas(&len_bk, v[k].data(), v[j+pc].data(), -t[k][j]);
                //mult_add(-t(k,j), v[k], v[j+pc]);	// v[j+pc] = v[j+pc] - z*v[k]
            }


            std::cout<<"9"<<std::endl;
            for(k=0; k<nd; ++k){ // step (9)
                //QCM_ASSERT(I[k]<j);
                vType w = dot_blas(&dim, v[I[j]].data(), v[j+pc].data());//v[I[k]]*v[j+pc];
                axpy_blas(&len_bk, v[I[k]].data(), v[j+pc].data(), -w);
                //mult_add(-w, v[I[k]], v[j+pc]); // v[j+pc] = v[j+pc] - z*v[I[k]]
                t[I[k]][j] = w;
            }

            vType w =  dot_blas(&dim, v[j].data(), v[j+pc].data()); //v[j]*v[j+pc];
            axpy_blas(&len_bk, v[j].data(), v[j+pc].data(), -w);
            //mult_add(-w, v[j], v[j+pc]);	// v[j+pc] = v[j+pc] - w*v[j]
            t[j][j] = w;

            std::cout<<"10-11"<<std::endl;
            // steps (10) and (11) combined
            for(k=0; k<nd; ++k) t[j][I[k]] = std::conj(t[I[k]][j]);



            std::cout<<"12"<<std::endl;
            // step (12) : test for convergence based on the lowest eigenvalues of the projected Hamiltonian
            double evalue_test;
            if(j>= 4*n_bk and j%n_bk==0){
                //matrix<vType> Hpr(j);
                //Hpr.assign(t);
				vType* Hpr = new vType[j * j]();
				for (int i = 0; i < j; i++) {
					for (int l = 0; l < j; l++) {
						Hpr[i * j + l] = t[i][l];
					}
				}
                //Moise: in the loop, we don't need the eigen vector, we need it only on output.
                //So we will compute it latter to save some time
                //evec_red.set_size(j);
                //evec_red.assign(Hpr);
                std::vector<double> evalues_tmp(j);
                evalues_tmp.resize(j);
                //Hpr.eigenvalues(evalues_tmp);
				heev_lapack('N', 'U', &j, Hpr, evalues_tmp.data());
                //TODO: we don't need all the eigenvalue nor the eigen vector, to optimize:
                //Only 2 eigenvalues are actually used

#ifdef BL_test
                for(size_t i=0; i<j; i++) fev << j << setprecision(10) << '\t' << evalues_tmp[i] << endl;
                fev << endl;
#endif

                evalue_test = abs(evalues_tmp[0]-ev_old); ev_old = evalues_tmp[0];
                if(evalue_test < dtol) converged = true;

                int num=0;
                for(size_t i=0; i<v.size(); i++) if(v[i].size()>0) num++;
                if(true){
                    std::cout.precision(10);
                    std::cout << "--> iteration " << j << ",\tdelta E = " << evalue_test << "\tgap = " << evalues_tmp[1]-evalues_tmp[0] << std::endl;
                }

                if(converged) break;
            }
        }
        M0 = j;
        std::cout<<"M0:"<<M0<<std::endl;
        vType* Hpr = new vType[j * j]();
        for (int i = 0; i < j; i++) {
            for (int l = 0; l < j; l++) {
                Hpr[i * j + l] = t[i][l];
            }
        }

        double* evalues = new double[j];
        heev_lapack('V', 'U', &j, Hpr, evalues);
        std::vector<double> energies = std::vector<double>(evalues, evalues + j);
		*sub_space_vectors = std::vector<vType>(Hpr, Hpr + j * j);
        std::cout<<"HEEV"<<std::endl;
        delete[] evalues;
        *product_c_omega = std::vector<vType>(n_bk * M0);
        std::cout<<"p:"<<P.size()<<std::endl;
        for (i = 0; i < n_bk; i++) {
            for (j = 0; j < M0; j++) {
                (*product_c_omega)[i*len_bk + j] = P[i][j];
            }
        }


        return energies;
	}


	double fund_energy(std::vector<vType>* fund_state, StatesArrType* states, int* deg){
		/***************************************************
		* Finds the fundamental energy by repeating the Lanczos algorithm until the minimum value has converged on a value
		*
		* Parameters
		* ----------
		* fund_state : (std::vector<double>*) fundamental state of the given Hamiltonian matrix
		* states	: (StatesArrType*) array of states of the subSpace
		* deg		: (int*) degeneracy of the fundamental
		*
		* Returns
		* -------
		* fund_energy: (double) fundamental energy
		****************************************************/
		if(verbose == -1) std::cout << "double fundEnergy(...) called\n";
		double fund_energy;
		int rows = states->get_length();

		if (rows > LANCZOS_SIZE) {
			fund_energy = lanczos_algorithm(fund_state, states, deg);
		}
		else {
            //Will do the same as above put with a smaller matrix
			vType* H = new vType[rows*rows]();

			states->matrix_creation(H);

            //print_matrix(H, rows, rows, 1, 3);

			double* eigen_values = new double[rows];
			heev_lapack('V', 'U', &rows, H, eigen_values);

			fund_energy = eigen_values[0];

			//Check degeneracy
			*deg = deg_fundamental_check(eigen_values, rows);
			delete[] eigen_values;

			if (*deg > 1) fund_state->resize(rows*(*deg));
			//Stores the fundamental vector and
            //if needed the degenerated ones too
			for (int j = 0; j < *deg; j++) {
				for(int i = 0; i<rows; i++){
					fund_state->at(i+j*rows) = H[i+rows*j];
				}
			}
			delete[] H;
		}

		return fund_energy;
	}
};



/*



template<typename TYPE, typename HilbertField>
bool bandLanczos(
				 TYPE &H,
				 vector<vector<HilbertField>> &phi,
				 vector<double> &evalues,
				 matrix<HilbertField> &evec_red,
				 matrix<HilbertField> &P0,
				 int &M0,
				 bool verb=false
				 )
{
	int i,j,k;
	int nd=0;			// number of deflated vectors
	int nvec;			// number of vectors currently allocated
	int nvec_max;		// maximum number of vectors currently allocated

	double accur_deflation = global_double("accur_deflation");
	double accur_band_lanczos = global_double("accur_band_lanczos");
	if(accur_band_lanczos<0.0) accur_band_lanczos = 0.0;
	size_t max_iter_BL = global_int("max_iter_BL");

	double band_lanczos_minimum_gap = global_double("band_lanczos_minimum_gap");
	bool no_degenerate_BL = global_bool("no_degenerate_BL");

	size_t dim = phi[0].size();

	if(verb) cout << "\nband Lanczos procedure with " << phi.size() << " starting vectors. Dimension " << dim << endl;

	// make sure the targeted number of iterations is a multiple of the number of starting vectors
	int pc = (int)phi.size();
	if(M0 > max_iter_BL) M0 = max_iter_BL;
	int M0p = M0/(int)phi.size();
	M0p++;
	M0p *= phi.size();
	M0 = M0p-pc;

	vector<vector<HilbertField>> v;  // trial and orthogonalized vectors
	v.assign(M0p,vector<HilbertField>());

	size_t I[M0p];
	matrix<HilbertField> t(M0);
	matrix<HilbertField> P((int)phi.size(),M0); // matrix of inner products <b[i]|v[j]>
	vector<int> def(M0);

	// step (1)
	for(i=0; i<phi.size(); ++i){
		v[i] = phi[i];
	}
	nvec = 2*pc;
	nvec_max = nvec;

	// main loop over j
	bool converged = false;
	double ev_old=1e12;
	for(j=0; j<M0; ++j){
    check_signals();
		double z = norm(v[j]); // step (3)
    if(z < accur_deflation){	// need to deflate vector (step (4))
			if(verb) cout << "deflating vector no " << j << endl;
			if(j >= pc){		// step (4a) [adjusted]
				I[nd] = j-pc;	// note : at any time, j > indices in I[]
				def[j-pc] = 1;
				nd++;
			}
			pc--;			// step (4b)
			if(pc==0) break;
			erase(v[j]);	// freeing memory
			nvec--;
			for(k=j; k<j+pc; ++k) {	// step (4c)
				v[k] = v[k+1];
			}
			erase(v[j+pc]);
			j--; continue;		// step (4d)
		}
		v[j] *= 1.0/z;
		if(j>=pc){
			t(j,j-pc) = z;  // step (5)
		}

		// dot products with the starting vectors
		for(k=0; k<phi.size(); ++k) P(k,j) = phi[k]*v[j];

		size_t jm = j+pc;
		for(k=j+1; k<jm; ++k) {	// step (6)
			HilbertField zz = v[j]*v[k];
			mult_add(-zz, v[j], v[k]); // v_k = v_k - (v_j*.v_k) v_j
			if(k>=pc){
				t(j,k-pc) = zz;
			}
		}

		// step (7)
		v[j+pc].resize(dim); nvec++;
		if(nvec > nvec_max) nvec_max = nvec;
		H.mult_add(v[j],v[j+pc]);

		int k0 = 0;	// step (8)
		if(j>pc){
			k0 = j-pc;
			if(def[k0-1]==0){ // freeing memory on the way
				erase(v[k0-1]);
				nvec--;
			}
		}
		for(k=k0; k<j; ++k){
			t(k,j) = conjugate(t(j,k));
			mult_add(-t(k,j), v[k], v[j+pc]);	// v[j+pc] = v[j+pc] - z*v[k]
		}

		for(k=0; k<nd; ++k){ // step (9)
			QCM_ASSERT(I[k]<j);
			HilbertField w = v[I[k]]*v[j+pc];
			mult_add(-w, v[I[k]], v[j+pc]); // v[j+pc] = v[j+pc] - z*v[I[k]]
			t(I[k],j) = w;
		}

		HilbertField w =  v[j]*v[j+pc];
		mult_add(-w, v[j], v[j+pc]);	// v[j+pc] = v[j+pc] - w*v[j]
		t(j,j) = w;

		// steps (10) and (11) combined
		for(k=0; k<nd; ++k) t(j,I[k]) = conjugate(t(I[k],j));

		// step (12) : test for convergence based on the lowest eigenvalues of the projected Hamiltonian

		double evalue_test;
		if(j>= 4*phi.size() and j%phi.size()==0){
			matrix<HilbertField> Hpr(j);
			Hpr.assign(t);
			//Moise: in the loop, we don't need the eigen vector, we need it only on output.
			//So we will compute it latter to save some time
			//evec_red.set_size(j);
			//evec_red.assign(Hpr);
			vector<double> evalues_tmp(j);
			evalues_tmp.resize(j);
			Hpr.eigenvalues(evalues_tmp);
			//TODO: we don't need all the eigenvalue nor the eigen vector, to optimize:
			//Only 2 eigenvalues are actually used

#ifdef BL_test
			for(size_t i=0; i<j; i++) fev << j << setprecision(10) << '\t' << evalues_tmp[i] << endl;
			fev << endl;
#endif

			evalue_test = abs(evalues_tmp[0]-ev_old); ev_old = evalues_tmp[0];
		  if(evalue_test < accur_band_lanczos) converged = true;

			int num=0;
			for(size_t i=0; i<v.size(); i++) if(v[i].size()>0) num++;
			if(verb){
				cout.precision(10);
				cout << "--> iteration " << j << ",\tdelta E = " << evalue_test << "\tgap = " << evalues_tmp[1]-evalues_tmp[0] << endl;
			}

			if (evalues_tmp[1]-evalues_tmp[0] < band_lanczos_minimum_gap and no_degenerate_BL){
        		qcm_ED_throw("band Lanczos: the gap between the first two eigenvalues is smaller than " + to_string(band_lanczos_minimum_gap));
			}
			if(converged) break;
		}
	}
	M0 = j;
	if(j==0) return false;

	//if(!converged)
	{
		matrix<HilbertField> Hpr(j);
		Hpr.assign(t);
		evec_red.set_size(j);
		evalues.resize(j);
		Hpr.eigensystem(evalues, evec_red);
	}
	P0.set_size((int)phi.size(),M0);
	P0.assign(P);

#ifdef BL_test
	fev << "\n\n#-----------------------------------\n";
	fev.close();
#endif

	if(verb) cout << M0 << " iterations" << endl;
	return true;
}
*/

