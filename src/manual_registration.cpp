#include <Rcpp.h>

// OpenCV
#include <opencv2/opencv.hpp>
#include "opencv2/shape/shape_transformer.hpp"

// Library
#include "auxiliary.h"
#include "image.h"
#include "metrics.h"
#include "matte_mi.h"

// Namespaces
using namespace Rcpp;
using namespace std;
using namespace cv;

// align images with TPS algorithm
void alignImagesTPS(Mat &im1, 
                    Mat &im2, 
                    Mat &im1Reg, 
                    Rcpp::List &keypoints, 
                    Rcpp::NumericMatrix query_landmark, 
                    Rcpp::NumericMatrix reference_landmark,
                    const bool invert_query, 
                    const bool invert_ref,
                    const bool compute_accuracy, 
                    Mat1d &coarse_ssim_map, 
                    std::map<std::string, double> &accuracy)
{

  // seed
  cv::setRNGSeed(0);
  RNG rng(12345);
  Scalar value;

  // Get landmarks as Point2f
  std::vector<cv::Point2f> query_mat = numericMatrixToPoint2f(query_landmark);
  std::vector<cv::Point2f> ref_mat = numericMatrixToPoint2f(reference_landmark);

  // get matches
  std::vector<cv::DMatch> matches;
  for (unsigned int i = 0; i < ref_mat.size(); i++)
    matches.push_back(cv::DMatch(i, i, 0));

  // message
  Rcout << "Running Coarse Alignment (Thin-Plate-Spline)" << endl;

  // calculate transformation
  Ptr<ThinPlateSplineShapeTransformer> tps = cv::createThinPlateSplineShapeTransformer(0);
  tps->estimateTransformation(ref_mat, query_mat, matches);

  // save keypoints 
  keypoints[0] = point2fToNumericMatrix(ref_mat);
  keypoints[1] = point2fToNumericMatrix(query_mat); 
  
  // transform image using trained tps
  im1Reg = warpTPSImage(im2, im1, tps, 
                        im2.rows, im2.cols, cv::INTER_LINEAR);
  
  // process 
  Mat im1Proc, im2Proc;
  cvtColor(im1Reg, im1Proc, cv::COLOR_BGR2GRAY);
  cvtColor(im2, im2Proc, cv::COLOR_BGR2GRAY);
  im1Proc = preprocessImage(im1Proc, invert_query, "None", "0");
  im2Proc = preprocessImage(im2Proc, invert_ref, "None", "0");
  
  // get alignment mask
  cv::Mat alignmentMask = generateOverlapMask(im2Proc,
                                              tps, 
                                              im1.size());
  
  // get alignment metrics
  if(compute_accuracy)
    accuracy = getAlignmentMetrics(im1Proc, im2Proc, alignmentMask, 
                                   "Coarse", coarse_ssim_map);
}

// align images with FLANN algorithm
void alignImagesAffineTPS(Mat &im1, 
                          Mat &im2, 
                          Mat &im1Reg, 
                          Mat &h, 
                          Rcpp::List &keypoints,
                          Rcpp::NumericMatrix query_landmark, 
                          Rcpp::NumericMatrix reference_landmark,
                          const bool invert_query, 
                          const bool invert_ref,
                          const bool run_Affine, 
                          const bool run_TPS,
                          const bool compute_accuracy, 
                          Mat1d &coarse_ssim_map,
                          Mat1d &fine_ssim_map,
                          std::map<std::string, double> &accuracy_coarse,
                          std::map<std::string, double> &accuracy_fine)
{
  // seed
  cv::setRNGSeed(0);
  RNG rng(12345);
  Scalar value;
  
  // Get landmarks as Point2f
  std::vector<cv::Point2f> query_mat = numericMatrixToPoint2f(query_landmark);
  std::vector<cv::Point2f> ref_mat = numericMatrixToPoint2f(reference_landmark);
  
  // get matches
  std::vector<cv::DMatch> matches;
  for (unsigned int i = 0; i < ref_mat.size(); i++)
    matches.push_back(cv::DMatch(i, i, 0));
  
  // calculate homography transformation
  Rcout << "Calculating" << (run_Affine ? " (Affine) " : " (Homography) ") << "Transformation Matrix" << endl;
  
  // warp image
  Mat im1Affine;
  std::vector<cv::Point2f> query_reg;
  if(run_Affine){
    h = estimateAffine2D(query_mat, ref_mat);
    cv::warpAffine(im1, im1Affine, h, im2.size());
    cv::transform(query_mat, query_reg, h);
  } else {
    h = findHomography(query_mat, ref_mat);
    cv::warpPerspective(im1, im1Affine, h, im2.size());
    cv::perspectiveTransform(query_mat, query_reg, h);
  }
  
  // get alignment metrics for Coarse registration
  cv::Mat alignmentMask = generateOverlapMask(im2.size(), 
                                              h, 
                                              im1.size());

  // get matte metric, process image before
  Mat im1Proc, im2Proc;
  cvtColor(im1Affine, im1Proc, cv::COLOR_BGR2GRAY);
  cvtColor(im2, im2Proc, cv::COLOR_BGR2GRAY);
  im1Proc = preprocessImage(im1Proc, invert_query, "None", "0");
  im2Proc = preprocessImage(im2Proc, invert_ref, "None", "0");
  
  // accuracy
  if(compute_accuracy)
    accuracy_coarse = getAlignmentMetrics(im1Proc, im2Proc, alignmentMask, 
                                          "Coarse", coarse_ssim_map);

  if(!run_TPS){
    
    // clone and exit
    im1Reg = im1Affine.clone();
    
  } else {
    
    // message
    Rcout << "Running Fine Alignment (Thin-Plate-Spline)" << endl;

    // calculate TPS transformation
    Ptr<ThinPlateSplineShapeTransformer> tps = cv::createThinPlateSplineShapeTransformer(0);
    tps->estimateTransformation(ref_mat, query_reg, matches);
    
    // save keypoints 
    keypoints[0] = point2fToNumericMatrix(ref_mat);
    keypoints[1] = point2fToNumericMatrix(query_reg); 
    
    // warp overlap mask
    alignmentMask = warpTPSImage(im2, alignmentMask, tps,
                                 im2.rows, im2.cols,
                                 cv::INTER_NEAREST);
    
    // transform image using trained tps
    im1Reg = warpTPSImage(im2, im1Affine, tps, 
                          im2.rows, im2.cols, cv::INTER_LINEAR);
    
    // get matte metric, process 
    // im2 is already processed
    Mat im1Proc;
    cvtColor(im1Reg, im1Proc, cv::COLOR_BGR2GRAY);
    im1Proc = preprocessImage(im1Proc, invert_query, "None", "0");
    if(compute_accuracy)
      accuracy_fine = getAlignmentMetrics(im1Proc, im2Proc, alignmentMask, 
                                          "Fine", fine_ssim_map);
  }
}