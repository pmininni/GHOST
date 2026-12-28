#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <onnxruntime_c_api.h>

static const OrtApi* g_ort = NULL;
OrtEnv* env;
OrtSessionOptions* session_options;
OrtSession* session;
OrtMemoryInfo* memory_info;

/**
 * Retrieves all output layer names for a given ONNX Runtime session.
 *
 * @param api       Pointer to the OrtApi struct (from OrtGetApiBase()->GetApi(...))
 * @param session   Pointer to the active OrtSession
 * @param out_count Output parameter that will hold the number of output layers
 * @return          Dynamically allocated array of null-terminated strings (char**), 
 *                  or NULL on failure. Caller must free this using free_output_names().
 */
char** get_output_names(const OrtApi* api, OrtSession* session, size_t* out_count) {
    if (!api || !session || !out_count) {
        return NULL;
    }

    OrtAllocator* allocator = NULL;
    OrtStatus* status = api->GetAllocatorWithDefaultOptions(&allocator);
    if (status != NULL) {
        fprintf(stderr, "Error getting default allocator: %s\n", api->GetErrorMessage(status));
        api->ReleaseStatus(status);
        return NULL;
    }

    // Get the total number of outputs
    size_t num_outputs = 0;
    status = api->SessionGetOutputCount(session, &num_outputs);
    if (status != NULL) {
        fprintf(stderr, "Error getting output count: %s\n", api->GetErrorMessage(status));
        api->ReleaseStatus(status);
        return NULL;
    }

    *out_count = num_outputs;
    if (num_outputs == 0) {
        return NULL;
    }

    // Allocate the array to hold the output name strings
    char** output_names = (char**)calloc(num_outputs, sizeof(char*));
    if (!output_names) {
        fprintf(stderr, "Memory allocation failed for output_names array.\n");
        return NULL;
    }

    for (size_t i = 0; i < num_outputs; i++) {
        char* ort_name = NULL;
        status = api->SessionGetOutputName(session, i, allocator, &ort_name);
        if (status != NULL) {
            fprintf(stderr, "Error getting output name at index %zu: %s\n", i, api->GetErrorMessage(status));
            api->ReleaseStatus(status);
            
            // Clean up any previously allocated strings on failure
            for (size_t j = 0; j < i; j++) {
                free(output_names[j]);
            }
            free(output_names);
            *out_count = 0;
            return NULL;
        }

        // Copy the string into standard heap memory (use _strdup on Windows)
        output_names[i] = strdup(ort_name);
        
        // Free the memory allocated by ONNX Runtime
        allocator->Free(allocator, ort_name);

        if (!output_names[i]) {
            fprintf(stderr, "Memory allocation failed duplicating string at index %zu.\n", i);
            for (size_t j = 0; j < i; j++) {
                free(output_names[j]);
            }
            free(output_names);
            *out_count = 0;
            return NULL;
        }
    }

    return output_names;
}

/**
 * Helper function to free the array returned by get_output_names.
 */
void free_output_names(char** names, size_t count) {
    if (!names) return;
    for (size_t i = 0; i < count; i++) {
        free(names[i]);
    }
    free(names);
}
// Helper to check for ORT errors
void check_status(OrtStatus* status) {
    if (status != NULL) {
        const char* msg = g_ort->GetErrorMessage(status);
        fprintf(stderr, "ONNX Runtime Error: %s\n", msg);
        g_ort->ReleaseStatus(status);
        exit(1);
    }
}

// Function callable from Fortran
void init_onnx_cnn(
    const char* model_path
) {
    // 1. Initialize API table
    if (g_ort == NULL) {
        g_ort = OrtGetApiBase()->GetApi(ORT_API_VERSION);
    }

    // 2. Create Environment and Session Options
    check_status(g_ort->CreateEnv(ORT_LOGGING_LEVEL_WARNING, "FortranONNX", &env));

    check_status(g_ort->CreateSessionOptions(&session_options));

    // 3. Disable thread pool oversubscription across MPI ranks
    check_status(g_ort->SetIntraOpNumThreads(session_options, 16));
    check_status(g_ort->SetInterOpNumThreads(session_options, 1));

    // 4. Create Session (load model)
    check_status(g_ort->CreateSession(env, model_path, session_options, &session));

    // 5. Memory Allocator Info
    check_status(g_ort->CreateCpuMemoryInfo(OrtArenaAllocator, OrtMemTypeDefault, &memory_info));
}

void run_onnx_cnn(
    const float* input_data,  // Pointer to flat input array
    int64_t* input_dims,     
    size_t num_dims,
    float* output_data,       // Buffer to store output results
    size_t output_size
) {
    // 1. Wrap input array into ORT Tensor
    size_t input_tensor_size = 1;
    for (size_t i = 0; i < num_dims; i++) {
        input_tensor_size *= input_dims[i];
    }

    OrtValue* input_tensor = NULL;
    check_status(g_ort->CreateTensorWithDataAsOrtValue(
        memory_info,
        (void*)input_data,
        input_tensor_size * sizeof(float),
        input_dims,
        num_dims,
        ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT,
        &input_tensor
    ));

    // Define Input and Output Tensor Names (Match your exported ONNX model input/output names)
//    const char* input_node_names[] = {"input"};   // Change to your model's input layer name
//    const char* output_node_names[] = {"output"}; // Change to your model's output layer name

    const char* input_node_names[] = {"onnx::Reshape_0"};   // Change to your model's input layer name

//  const char* output_node_names[] = {"257"}; // Change to your model's output layer name
    size_t output_count = 0;
    char** output_node_names = get_output_names(g_ort, session, &output_count);
    if (output_node_names == NULL || output_count == 0 ) {
      printf("Error: no valid output names\n");
      exit(1);
    }

    // 2. Run Inference
    OrtValue* output_tensor = NULL;
    check_status(g_ort->Run(
        session,
        NULL,
        input_node_names,
        (const OrtValue* const*)&input_tensor,
        1,
        output_node_names,
        1,
        &output_tensor
    ));

    // 3. Copy output data back to Fortran array buffer
    float* float_out;
    check_status(g_ort->GetTensorMutableData(output_tensor, (void**)&float_out));
    for (size_t i = 0; i < output_size; i++) {
        output_data[i] = float_out[i];
    }
    // Cleanup
    g_ort->ReleaseValue(output_tensor);
    g_ort->ReleaseValue(input_tensor);
    free_output_names(output_node_names, output_count);
}

void close_onnx_cnn()
{
    g_ort->ReleaseMemoryInfo(memory_info);
    g_ort->ReleaseSession(session);
    g_ort->ReleaseSessionOptions(session_options);
    g_ort->ReleaseEnv(env);
}


