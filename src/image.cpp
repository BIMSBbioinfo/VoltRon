#include <Rcpp.h>

// OpenCV
#include <opencv2/opencv.hpp>
#include "opencv2/shape/shape_transformer.hpp"

// Internal functions
#include "auxiliary.h"

using namespace Rcpp;
using namespace std;
using namespace cv;
//
////
// processing
////

// process images before keypoint detection
cv::Mat preprocessImage(Mat &im, const bool invert, const char* flipflop, const char* rotate)
{
  // normalize
  Mat imNorm;
  cv::normalize(im, imNorm, 0, 255, cv::NORM_MINMAX, CV_8UC1);
  
  // rotate image
  Mat imRotate;
  if(atoi(rotate) > 0){
    cv::rotate(imNorm, imRotate, (atoi(rotate)/90)-1);
  } else {
    imRotate = imNorm;
  }
  
  // Flipflop image
  Mat imFlipFlop;
  if(strcmp(flipflop, "Flip") == 0){
    cv::flip(imRotate, imFlipFlop, 0);
  } else if(strcmp(flipflop, "Flop") == 0){
    cv::flip(imRotate, imFlipFlop, 1);
  } else if(strcmp(flipflop, "None") == 0){
    imFlipFlop = imRotate;
  }
  
  // invert/negate image and full processed image
  Mat imProcess;
  if(invert) {
    cv::bitwise_not(imFlipFlop, imProcess);
  } else {
    imProcess = imFlipFlop;
  }
  
  // return
  return imProcess;
}

// revert the processing on registrated images using the reference image
cv::Mat reversepreprocessImage(Mat &im, const char* flipflop, const char* rotate)
{
  
  // Flipflop image
  Mat imFlipFlop;
  if(strcmp(flipflop, "Flip") == 0){
    cv::flip(im, imFlipFlop, 0);
  } else if(strcmp(flipflop, "Flop") == 0){
    cv::flip(im, imFlipFlop, 1);
  } else if(strcmp(flipflop, "None") == 0){
    imFlipFlop = im;
  }
  
  // rotate image
  Mat imRotate;
  if(atoi(rotate) > 0){
    cv::rotate(imFlipFlop, imRotate, ((360-atoi(rotate))/90)-1);
  } else {
    imRotate = imFlipFlop;
  }
  
  // return
  return imRotate;
}

cv::Mat resize_image(cv::Mat &im, int width)
{
  // calculate resize factor
  int resized_cols = width;
  int resized_rows = (int) round(im.rows * ((double)width / im.cols));
  
  // resize image
  Mat im_resized;
  cv::resize(im, im_resized, cv::Size(resized_cols,resized_rows),0,0,cv::INTER_AREA);
  return im_resized;
}

std::vector<cv::KeyPoint> resize_keypoints(std::vector<cv::KeyPoint> &keypoints, 
                                           cv::Mat &im,
                                           int width)
{
  // scale factor
  float factor = (float) width / im.cols;
  
  // scale keypoints
  std::vector<cv::KeyPoint> new_keypoints;
  for (int i = 0; i < keypoints.size(); i++) {
    cv::KeyPoint kp = keypoints[i];
    kp.pt.x *= factor;
    kp.pt.y *= factor;
    new_keypoints.push_back(kp);
  }
  
  // return
  return new_keypoints;
}

void scaledDrawMatches(cv::Mat im1, std::vector<cv::KeyPoint> &keypoints1, 
                       cv::Mat im2, std::vector<cv::KeyPoint> &keypoints2,
                       std::vector<cv::DMatch> &top_matches,
                       cv::Mat &imMatches)
{
  // resize keypoints
  keypoints1 = resize_keypoints(keypoints1, im1, 500);
  keypoints2 = resize_keypoints(keypoints2, im2, 500);

  // resize images
  im1 = resize_image(im1, 500);
  im2 = resize_image(im2, 500);
  
  // draw matches
  drawMatches(im1, keypoints1, im2, keypoints2, top_matches, imMatches);
}

cv::Mat warpTPSImage(const cv::Size& ref_size,
                     cv::Mat& query_image, 
                     Ptr<ThinPlateSplineShapeTransformer>& tps, 
                     const int border_y,
                     const int border_x,
                     const int interpolation){
  
  // determine extension limits for both images
  int y_max = max(query_image.rows, border_y);
  int x_max = max(query_image.cols, border_x);

  // extend images
  cv::copyMakeBorder(query_image, query_image,
                     0.0, (int) (y_max - query_image.rows),
                     0.0, (x_max - query_image.cols),
                     cv::BORDER_CONSTANT, Scalar(0, 0, 0));

  // transform image
  cv::Mat query_image_reg;
  tps->warpImage(query_image, query_image_reg, interpolation);

  // resize image
  query_image_reg  = query_image_reg(
    cv::Range(0,ref_size.height),
    cv::Range(0,ref_size.width));
  
  // return 
  return query_image_reg.clone();
}

cv::Mat warpTPSImage(cv::Mat& ref_image,
                     cv::Mat& query_image,
                     Ptr<ThinPlateSplineShapeTransformer>& tps,
                     const int border_y,
                     const int border_x,
                     const int interpolation){
  return warpTPSImage(ref_image.size(), query_image, tps,
                      border_y, border_x, interpolation);
}

void warpImage(const cv::Size& ref_size,
               cv::Mat& query_image, 
               Rcpp::List mapping,
               const bool to_canvas){
  
  cv::Mat im_temp;
  
  // list 
  int n = mapping.size();
  
  // the last mapping warps the image to the reference image (unless asked
  // otherwise), the ones before warp it to a square canvas that holds the
  // reference image in any orientation (rotations of 90 and 270 degrees swap
  // its width and height)
  int side = std::max(ref_size.width, ref_size.height);
  cv::Size canvas_size(side, side);

  // iterate over the list 
  for(int i=0; i<n; i++) {

    // the size of the image the current mapping warps to
    cv::Size target = (i == n - 1 && !to_canvas) ? ref_size : canvas_size;
    
    // get the current mapping
    Rcpp::List cur_mapping = mapping[i];
    
    // Get transformation matrix
    cv::Mat h = numericMatrixToMat(cur_mapping[0]);
    if(h.cols > 0){
      
      // transform coordinates
      if(h.rows == 2){
        cv::warpAffine(query_image, im_temp, h, target);
      } else {
        cv::warpPerspective(query_image, im_temp, h, target);
      }
      query_image = im_temp;
    } 
    
    // non-rigid warping
    if(cur_mapping[1] != R_NilValue){
      
      // get landmarks
      Rcpp::List keypoints = cur_mapping[1];
      std::vector<cv::Point2f> ref_mat = numericMatrixToPoint2f(keypoints[0]);
      std::vector<cv::Point2f> query_mat = numericMatrixToPoint2f(keypoints[1]);
      
      // get matches
      std::vector<cv::DMatch> matches;
      for (unsigned int i = 0; i < ref_mat.size(); i++)
        matches.push_back(cv::DMatch(i, i, 0));
      
      // calculate transformation
      Ptr<ThinPlateSplineShapeTransformer> tps = cv::createThinPlateSplineShapeTransformer(0);
      
      // estimate transformation
      tps->estimateTransformation(ref_mat, query_mat, matches);
      
      // transform image using trained tps
      im_temp = warpTPSImage(target, query_image, tps,
                             target.height, target.width, cv::INTER_LINEAR);
      
    } else {
      
      // pass registered object
      im_temp = query_image;
    }
    
    query_image = im_temp;
  }
}
  
// warp the query image onto the reference image, of which only the size
// (width1, height1) is needed, or onto the square canvas of warpImage
// [[Rcpp::export]]
Rcpp::RawVector warpRcppImage(Rcpp::RawVector query_image,
                              Rcpp::List mapping,
                              const int width1, const int height1,
                              const int width2, const int height2,
                              const bool to_canvas = false)
{
  // Read image to be aligned
  cv::Mat im = imageToMat(query_image, width2, height2);
  
  // warp image
  warpImage(cv::Size(width1, height1), im, mapping, to_canvas);
  
  // return
  return matToImage(im);
} 

/////
// Legacy ////
/////

// [[Rcpp::export]]
Rcpp::RawVector warpImageAuto(Rcpp::RawVector ref_image, Rcpp::RawVector query_image, 
                              Rcpp::List mapping,
                              const int width1, const int height1,
                              const int width2, const int height2)
{
  // Get transformation matrix
  cv::Mat h = numericMatrixToMat(mapping[0]);
  
  // Read reference image
  cv::Mat imReference = imageToMat(ref_image, width1, height1);
  
  // Read image to be aligned
  cv::Mat im = imageToMat(query_image, width2, height2);
  
  // transform coordinates
  Mat imWarp;
  cv::warpPerspective(im, imWarp, h, imReference.size()); 
  
  // non-rigid warping
  cv::Mat imReg;
  if(mapping[1] != R_NilValue){
    
    // get landmarks
    Rcpp::List keypoints = mapping[1];
    std::vector<cv::Point2f> ref_mat = numericMatrixToPoint2f(keypoints[0]);
    std::vector<cv::Point2f> query_mat = numericMatrixToPoint2f(keypoints[1]);
    
    // get matches
    std::vector<cv::DMatch> matches;
    for (unsigned int i = 0; i < ref_mat.size(); i++)
      matches.push_back(cv::DMatch(i, i, 0));
    
    // calculate transformation
    Ptr<ThinPlateSplineShapeTransformer> tps = cv::createThinPlateSplineShapeTransformer(0);
    tps->estimateTransformation(ref_mat, query_mat, matches);
    
    // determine extension limits for both images
    int y_max = max(imWarp.rows, imReference.rows);
    int x_max = max(imWarp.cols, imReference.cols);
    
    // extend images
    cv::copyMakeBorder(imWarp, imWarp, 0.0, (int) (y_max - imWarp.rows), 0.0, (x_max - imWarp.cols), cv::BORDER_CONSTANT, Scalar(0, 0, 0));
    
    // transform image
    tps->warpImage(imWarp, imReg);
    
    // resize image
    // cv::resize(im1Reg, im1Reg, im2.size());
    cv::Mat imReg_cropped  = imReg(cv::Range(0,imReference.size().height), cv::Range(0,imReference.size().width));
    imReg = imReg_cropped.clone();
    
  } else {
    
    // pass registered object
    imReg = imWarp;
  }
  
  // return
  return matToImage(imReg);
}


// [[Rcpp::export]]
Rcpp::RawVector warpImageManual(Rcpp::RawVector ref_image, Rcpp::RawVector query_image, 
                                Rcpp::List mapping,
                                const int width1, const int height1,
                                const int width2, const int height2)
{
  // Get landmarks as Point2f and transformation matrix
  cv::Mat h = numericMatrixToMat(mapping[0]);
  Rcpp::List keypoints = mapping[1];
  std::vector<cv::Point2f> ref_mat = numericMatrixToPoint2f(keypoints[0]);
  std::vector<cv::Point2f> query_mat = numericMatrixToPoint2f(keypoints[1]);
  
  // Read reference image
  cv::Mat imReference = imageToMat(ref_image, width1, height1);
  
  // Read image to be aligned
  cv::Mat im = imageToMat(query_image, width2, height2);
  
  // transform coordinates
  Mat imWarp;
  if(h.cols > 0){
    cv::warpPerspective(im, imWarp, h, imReference.size()); 
  } else {
    imWarp = im;
  }
  
  // get matches
  std::vector<cv::DMatch> matches;
  for (unsigned int i = 0; i < ref_mat.size(); i++)
    matches.push_back(cv::DMatch(i, i, 0));
  
  // calculate transformation
  Ptr<ThinPlateSplineShapeTransformer> tps = cv::createThinPlateSplineShapeTransformer(0);
  tps->estimateTransformation(ref_mat, query_mat, matches);
  
  // determine extension limits for both images
  int y_max = max(imWarp.rows, imReference.rows);
  int x_max = max(imWarp.cols, imReference.cols);
  
  // extend images
  cv::copyMakeBorder(imWarp, imWarp, 0.0, (int) (y_max - imWarp.rows), 0.0, (x_max - imWarp.cols), cv::BORDER_CONSTANT, Scalar(0, 0, 0));
  
  // transform image
  cv::Mat imReg;
  tps->warpImage(imWarp, imReg);
  
  // resize image
  // cv::resize(im1Reg, im1Reg, im2.size());
  cv::Mat imReg_cropped  = imReg(cv::Range(0,imReference.size().height), cv::Range(0,imReference.size().width));
  imReg = imReg_cropped.clone();
  
  // return
  return matToImage(imReg);;
}